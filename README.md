# Fixed-flow cold plate

**Can one plate cut pumping power by 20% without making either temperature measure worse? Or can it cut both temperature rises by 20% without using more hydraulic power?** For the precise model below, the computer-assisted theorem excludes both possibilities. It does so without having to optimize the hot spots.

[Read the complete 29-page proof](verification/paper.pdf) · [Check it locally](verification/README.md) · [Inspect all 56 bounds](verification/BOUNDS.md) · [Download the table](verification/bounds.csv) · [Try the engineering benchmark](benchmark/README.md)

**Short route for a single pressure cap.** The [four-page supplement](short-proof/direct.pdf) gives a direct reduction. It uses the original thermal certificates. Its [two exact checks](short-proof/README.md) reproduce both published columns at all 56 caps. The full proof below remains the basis for the thermal inputs.

**Research status.** OpenAI ChatGPT and Codex contributed substantially to the mathematical strategy, derivations, computations, software and writing. This working paper has no human byline. No external peer review, independent human verification or hardware validation is claimed. See [what is checked and what remains open](verification/REVIEW.md).

## Use the result

| Your task | Start here | What you can check |
|---|---|---|
| Verify the mathematics | [Exact question](verification/problem.txt) and [proof](verification/paper.pdf) | Follow the continuum argument, examine the corrections and regenerate the numerical inequalities. |
| Audit the simplified argument | [Direct pressure bound](short-proof/README.md) | Check the two targets without sweeping the intervening pressure intervals. This shortcut concerns the last reduction only. |
| Evaluate a thermal solver | [Model](benchmark/pilot/MODEL.md), [loads](benchmark/pilot/case.json), [geometries](benchmark/pilot/designs.json) | Record your estimates before consulting the example results. Test error intervals against a necessary continuum interval. |
| Check design rankings | [Two-page brief](benchmark/brief.pdf) and [tasks](benchmark/pilot/TASKS.md) | Separate a geometry change from a change in mesh. Compare like loads and all three performance metrics. |
| Try an optimization interface | [Optional external EngiBench adapter](benchmark/integrations/README.md) | Exercise the existing five-load numerical example. Its discrete input encoding covers only part of the continuous theorem domain. |
| Rebuild the paper | [Source and build guide](manuscript/BUILD.md) | Typeset the complete argument with its two vector figures. |

## The decision in two rows

All five loads must use **one geometry**. In each load the prescribed total flow determines the common pressure head. Each metric is the worst of the five ratios to the eight-duct reference U8 at matching loads. Let M and U be the candidate and reference mean rises on the heated face for the uniform fourth load. The worst mean ratio is at least M/U, with 0 < U ≤ 15.58914 K.

| Target | Necessary mean condition | Proven design floor at the closed power cap | Contradiction |
|---|---:|---:|---:|
| A · Hydraulic power ≤ 80% of reference, both rises no larger | M ≤ 15.58914 K | M ≥ 15.67237 K | 0.08323 K |
| B · Hydraulic power no larger, both rises ≤ 80% of reference | M ≤ 12.471312 K | M ≥ 13.53229 K | 1.060978 K |

A single violated mean condition suffices whatever the peak. The proof covers 5–14 straight rectangular ducts of continuously variable dimensions and positions subject to the stated constraints. It combines a coupled thermal and hydraulic bound over 10,655 continuous section boxes with a separate reference estimate. These boxes cover ranges of sections. They are not 10,655 sampled devices.

The table bounds part of the attainable frontier. U8 is a feasible reference. Its global optimality, the exact frontier, the best design and the nonuniform peak values remain undetermined. The assumptions include a fixed footprint and liquid area, steady conjugate conduction and advection, constant properties, fully developed water flow, an inlet temperature imposed only on the liquid and ideal contact. Headers, entrance effects, contact layers, pump efficiency and manufacturing variation are outside the claim.

## Reproduce the certificate

Use an extracted copy of the complete repository. Review the [arithmetic and integrity requirements](verification/README.md) first. The recorded full replay used 64-bit CPython 3.12.16 with NumPy 2.3.5. From the repository root, with that environment provisioned, run these two commands separately.

~~~sh
cd verification
python -I -B run.py
python -I -B -S check_reduction.py
~~~

Require successful exits, the full pass line, the conditional pass line and matching regenerated and supplied corner hashes. The main program reads only the local compressed witness as scientific input. The short check assumes the corner inequalities and the reference ledger. An additional [rational audit](verification/README.md#check-all-56-uniform-mean-floors) checks every uniform-mean column entry from the supplied corners. A program cannot establish that the written proof faithfully represents the PDE. The analytical steps require review.

## Why the engineering comparison is useful

On the same finest grid lines, two finite-volume schemes produced U8 mean rises of **17.08595 K** and **11.78336 K**. Both closed the heat budget closely. Both fall outside the mathematical interval **[13.53229, 15.58914] K** if the model and proof premises hold. Their conductive inlet losses differ substantially. The cause remains unresolved. Neither estimate enters the proof. [Numerical observations and limitations](benchmark/RESULTS.md)

The repository includes the synthetic case, saved numerical results, verification sources and numerical evidence needed to inspect this claim. No cloud account, proprietary package or network service is required for verification after installing the specified dependencies.

[Attribution and citation](CITATION.md) · [Licence map](LICENSE.md) · [File digests](SHA256SUMS)
