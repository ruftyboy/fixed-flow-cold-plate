# How to review the corrected theorem

The [paper](paper.pdf) contains the complete argument. The [original statement](problem.txt) is a self-posed engineering question. It has no official challenge number. This note identifies the claims and the points most useful to audit. The [guide](README.md) describes the file format, execution and arithmetic assumptions.

## The claim and its limits

In the specified model, geometry is fixed across all five loads. The pressure adjusts to meet each prescribed total flow. The common head and the shared duct geometry tie conductance to the thermal cost. Hydraulic power is flow times pressure drop. Under the assumed linear flow law its ratio to U8 is independent of the load. The uniform fourth load therefore gives a necessary mean-temperature test at either power cap.

* At a power ratio at most 0.8 the candidate mean is at least 15.67237 K, above the U8 ceiling of 15.58914 K.
* At a power ratio at most one the candidate mean is at least 13.53229 K, above 80% of that ceiling, or 12.471312 K.

A maximum over like-load ratios contains that particular ratio. Both targets fail even if all the peak inequalities are deleted. This logic leaves peak temperatures unspecified. The 56 cumulative bounds give an outer exclusion. Passing a lower bound cannot establish feasibility. The scalar in Section 10 lies in [1.001, 1.25]. Neither attainment nor a sharp three-dimensional frontier is asserted.

## What was corrected

1. **Matrix interval product, Section 9.** For lower endpoints x, y and outward widths dx, dy, the perturbation estimate retains |x| dy + dx (|y| + dy), componentwise magnitudes with matrix multiplication. Dropping dx dy would already fail for the product of two intervals [0,1]. `literal_product` includes the term and a separate rounding allowance.
2. **Liquid correction before aspect interpolation, Section 7.3.** A common error allowance cannot in general be put inside a root mean square. With equal weights on norms 0 and 2, adding 1 after the norm gives √2 + 1, which exceeds √5. Correct the actual source at both endpoints before mixing, use the same interpolation for the conormal and inflate the whole corrected squared cost by the metric factor. Inspect `section_values` and the associated source and tail terms.
3. **Wet axial jump, Section 8.** The backward reconstruction in `flux` carries the jump through the first wet layer. Omitting it changes conservation. Review the nonzero jump, the outlet energy, the rim and vertex treatment and the allowances for velocity, projection and dry divergence.

The corrected proof and the verification programs here use the same physical problem and witnesses. Earlier exploratory variants are unnecessary. The inlet correction in the proof is distinct from the still unexplained difference between the two later numerical simulations.

## Suggested independent audit

| Question to ask | Evidence to inspect |
|---|---|
| Are the geometry, material constants, five loads and ratios the ones requested? | Compare `problem.txt` directly with Sections 2–3. Trace the liquid-only inlet condition, zero conductive outlet flux and pressure law. |
| Why does a signed test bound every design? | Follow the weak energy argument and inlet tie in Section 5. Check the signs and integrability of the mixed-boundary terms. |
| Is the reconstructed current conservative? | Check Section 6, including interface, corner and end fluxes, disjoint metal returns and the solid floor contribution. |
| Is the continuous design class covered? | Review Section 7, area and aspect partitions, both orientations, all admissible counts, source corrections, modal tails and outward pressure filtering. The corners are witnesses for boxes. Corner sampling alone would be insufficient. |
| Is the reference ceiling justified? | Inspect Section 8's symmetry, mixed inlet, edge and vertex fields, common trace, outlet term, stream jumps and error ledger. Rebuild Table 3 from `witness.xz` with `run.py`. |
| Is arithmetic conservative? | Compare Section 9 to elementary function enclosures, interval widths, reduction lengths, binary64 assumptions and integer scaling. Check the actual arithmetic used by your NumPy installation. |
| Do the reported inequalities follow? | Compare both corner hashes. Follow Section 10 and the conditional reductions. Inspect [all 56 rows](BOUNDS.md) and their cap interpretation. |

## Evidence status

The originating project previously ran the corrected full checker on 64-bit Windows with CPython 3.12.16 and NumPy 2.3.5. Its standard output matched all 75 lines in `example.txt`. The standard-library decision check reported conditional success and the corner digests agreed. The run described in Section 10 used NumPy 2.2.6 before the corner digest was added. Timings describe specific runs and have no comparative significance.

A separate rational calculation matched all 56 uniform-mean floors in the saved transcript. Its mathematical loop is provided in `check_caps.py`. The file adapter now reads the extracted files directly and compares a supplied numerical record. That packaging change has been inspected statically and has not been run as part of this release preparation. The two original checkers and their input data are unchanged. The paper's status text and disclosure were edited for dissemination. No solver or proof search was repeated for packaging.

This is computer-assisted research. OpenAI ChatGPT and Codex contributed substantially to the mathematical strategy and derivation, construction of certificates, implementation, calculations, error investigation, literature search and writing. No AI system is listed as an author. No human byline or independently established human verification is claimed. The work has received no external peer review. The certificate relies on the written analysis, faithful implementation and the stated arithmetic model. It is not a proof-assistant development.

## Numerical discrepancy

For U8 the hydraulic ratio is one. The second floor and the reference ceiling imply an interval of [13.53229, 15.58914] K for the true mean in load 4. In a separate finite-volume comparison on matching grid lines, the cell estimate was 17.08595 K and the vertex estimate was 11.78336 K. They predicted about 0.04346 W and 8.51339 W of conductive loss through the liquid inlet respectively. Both integrated heat budgets closed to within 10⁻⁹ W. The source of the disagreement remains open. Boundary treatment, interface handling and reconstruction of the measured quantity warrant scrutiny. The proof uses neither simulation. A conflict calls for checking both the numerical setup and the proof assumptions.

There are no prototype measurements, system energy savings or product qualification claims. Even small model changes can matter to an 83.23 millikelvin separation.
