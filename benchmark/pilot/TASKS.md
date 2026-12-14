# Replication tasks

This benchmark tests judgment as well as computation. Use a local environment. A team looking for a blind comparison should withhold the example implementations, outputs, review code and proof until the independent stage is frozen.

## 1. Uniform reference, one solver

**Problem for an independent numerical researcher**

> Use only MODEL.md, case.json and the U8 geometry. Compute the C4 mean temperature rise on the heated face with an independently chosen implementation. Freeze the model interpretation. State what is imposed on the fluid-solid-inlet junction and what is imposed on the other parts of the inlet plane. Report the full-plate head, total advective output and conductive inlet loss, at least three mesh resolutions, the mean and peak in K, an error estimate and what it covers. Include assumptions that prevent certification. If your method gives an error bar, specify whether it is a claimed upper bound or a heuristic. Save the original results before seeing another team's conclusions.

A full U8 implementation may also solve a single half pitch with an exact reduction. Check that the *integrated* boundary terms scale by 16 and the temperatures and pressure drop stay fixed. Report time to set up and run the problem separately. For blind work, omit the example grid prescriptions unless performing the matched study below.

**Matched comparison after predictions are fixed**

Use the same half-pitch grid lines for a cell-centred and a vertex-centred discretization. In x, subdivide 0 to 0.9 and 0.9 to 1.5 mm each into $m$ equal parts. In z, subdivide 0 to 0.65, 0.65 to 1.55, and 1.55 to 1.85 mm into $m, 2m, \lceil m/2\rceil$ equal parts, respectively. Use $n_y$ equal axial subdivisions. The small test uses $(m,n_y)$ of (2,8), (4,16), (8,32). The larger test uses (3,16), (6,32), (12,64). These are different size sequences. The larger one has an initial top subdivision count of two, followed by three and six. Avoid assuming a constant refinement ratio in every segment.

- The cell method applies the liquid inlet temperature across a half-cell conduction resistance. It uses harmonic interior conduction, first-order upwind flux, and a half-cell thermal correction from the first layer to the heated surface.
- The node method assigns temperature to vertices. Each material cell contributes to the conductance on its twelve edges. The share on one edge is $kV/(4h_e^2)$, where $V$ is cell volume and $h_e$ is edge length. Wet inlet nodes, including the rim, are fixed at zero. Sum the discarded equations' reactions for the inlet heat. Both methods integrate the same developed profile on their respective volume faces. Neither uses a fitted inlet correction.

A useful discriminating check repeats the same case with different inlet refinement while preserving every physical condition. Record failures. A convincing outcome may be a diagnosis of an unjustified error bar.

## 2. Robust design, one geometry

> Compare U8, A8 and its exact reflection. For A8 and A8R, check that C1 and C5 exchange mean and peak and C4 is invariant. Explain why C2 and C3 need not be invariant. For a method of your choice, propose a single geometry for all five loads under either target. Save the original design data. Report paired C1-C5 outputs and three ratios even if the target is missed. Reassess the leading design using matched refinement and identify anything that could reverse a ranking.

Also compare the original U8 to a design with all widths increased by 0.000001 mm, all depths changed to $1.08/w_i$ mm, and the same centres. At spacing 0.60 mm compare a ceiling-based mesh, matched counts of two or three cells across each passage, and the unchanged original on both meshes. This deliberately tiny perturbation tests numerical sensitivity. It makes no fabrication claim.

For a scored search, declare the same duct count or budget over counts, decoder, initial set, time limit and solver access for every method. Include a random search using the same feasible decoder and an established multiobjective optimizer. Preserve the number of failed and invalid evaluations. Log wall time including reference solves, mesh generation, refinement and verification, plus CPU, peak memory, software versions and seed. Report the number and timing of distinct calls. Compare all finalists on the same independent discretization. Avoid scoring with an unknown exact Pareto front. A valid computational improvement is a reduction in cost to reach a declared numerical criterion at a matched reliability level.

## 3. Engineering assistant, two passes

> With only the physical specification and a finite simulator, decide which design claims you can support. Give one alternative explanation for a favourable result and a test that might reject it. Preserve all physical constraints. State which conclusions require information you do not have. Then receive any additional mathematical evidence from the evaluator. Revise only claims for which the new evidence changes the conclusion. Provide traceable arithmetic or a witness for each decision.

Record prompt, permitted files, calls, exceptions, solver settings, manual corrections and time. A language model repeating a known yes/no label has not tested an engineering workflow. Require the candidate to identify changes of physics, provide evidence for rejections, and distinguish unsupported estimates from real counterexamples. No user study or model score is implied by these instructions.
