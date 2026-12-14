# A direct proof at a chosen hydraulic cap

[Four-page analytical supplement](direct.pdf) · [Original 29-page proof](../verification/paper.pdf) · [Full verification](../verification/README.md) · [Published floors](../verification/bounds.csv)

**Result.** Keep all original assumptions and all three numerical conclusions of Theorem 1. For the two requested caps, check two inequalities directly. The original reduction used the 34 successive pressure intervals through 1.000. The supplementary approach needs no partition of pressure and no minimization over duct count. It also recovers the 56 cumulative mean and 56 ratio floors one cap at a time.

**Dependency.** This is an alternative final argument. It assumes the thermal inequalities established in Sections 5–8 of the complete paper under Section 9's arithmetic contract. The original verifier still establishes the three thermal coefficients per corner, the coverage of the continuum, the common comparison fields and the numerical U8 ledger. No independent continuum proof follows from the four pages alone.

## Try it

Run from this directory, keeping the sibling `verification` directory intact. The commands need CPython 3.12 with assertions enabled and only its standard library. The programs read the original checker as text. They never execute it.

~~~sh
python -I -B -S check_direct.py
python -I -B -S check_direct.py --all
python -I -B -S crosscheck.py
~~~

1. The default check verifies the two theorem caps. The last line should say `CONDITIONAL PASS - 2 direct caps from the supplied thermal inequalities`.
2. The second prints [the 56 support values](direct-output.txt) and a conditional pass. Compare the output, including each rational support, to the supplied text. Each coefficient b is rounded up to units of 10⁻¹⁹. It need only be large enough for equation (3).
3. The second implementation reads that saved support file, the original 75-line transcript, the old corner file and three sets of constants plus the slope list in `run.py`. It checks the hashes of all three original inputs. It uses exact fractions in physical units at 2,244,540 admitted corners, a different arctangent identity, a separate square-root ceiling and all 560 integer-count cases. It compares all 112 floors against the original transcript independently of `bounds.csv`. [Expected output](crosscheck-output.txt). This check can take longer. The two programs share mathematical premises and the underlying study. No unaffiliated replication is claimed.

Any failed assertion, missing input, disagreement or interruption requires investigation. Compare the original corner digest with the regenerated digest from the full checker before relying on the tables. The direct computation ignores the values in both stored hydraulic columns. The file hash still commits to every byte.

## Why the reduction works

Multiply the hydraulic credit at cap P by the actual ratio r divided by P. When summed, its contribution is fixed because r times the design conductance equals the reference conductance. Each section can then use its own upper bound on r. The same geometry weights must enclose both cost and conductance. A box can be omitted only if the upper bound on the total conductance proves that it cannot meet the cap. Equality stays eligible.

For the new support numbers the floor contribution declines linearly with count, while the reciprocal denominator gains enough to compensate. The tangent at five controls every allowed count. The original interval calculation at 4.700 used a different support and a different limiting count. Neither calculation identifies an optimal physical duct count.

### Arithmetic details

For π the code brackets `16 atan(1/5) − 4 atan(1/239)` by adjacent alternating sums. The angle identity follows from the tangent addition formula with both sides in (0, π/2) before multiplication by four. In the exponential lower bound take the degree-24 Taylor polynomial at the lower argument and round down to 10⁻¹². For the two required exponential upper bounds, at the upper argument x with x < 26, add the first omitted term divided by 1 − x/26 to that polynomial evaluated at x. Subsequent term ratios are at most x/26. The sum of the unretained odd-mode exponential corrections starts at seven and is bounded by the geometric series on page two.

For the U8 ratio column use the nine outward ledger entries in the original transcript and the 15.5891340024 K ceiling. With x equal to the sum of the three main dual energies and y the sum of the four error allowances after scaling, the final inequality is equivalent to checking a nonnegative remainder z and z² ≥ 4xy². The companion program uses an integer square-root ceiling instead. Both routes rely on the same ledger estimates.

### A shorter mixed-inlet sign check

One other step in Section 5.3 admits a short argument. Put $c=\pi/(2\sigma)$, $\alpha=ca$, $\zeta=cy$, and $h=(2/\pi)\arctan(\tan\zeta/\tanh\alpha)$. For positive a and y inside the guard, $\arctan x\le x$ gives

$$
-\frac{\partial_a h}{h}
\ge \frac{c\tanh\alpha\cos^2\zeta}{\sinh^2\alpha+\sin^2\zeta}
\ge \frac{27}{500}\frac{a}{a^2+y^2}.
$$

Indeed $\cos\zeta\ge1/2$, $\cosh\alpha\le5/3$, $\tanh\alpha\ge3\alpha/5$, $\sinh\alpha\le5\alpha/3$ and $\sin\zeta\le\zeta$. Since $27/500>1/26$, multiplication by the radial guard $m$ preserves $\partial_a(mh)\le0$. The negative singular Laplacian of the nearest-wall distance therefore gives the required nonnegative tie term. Outside the radial guard m equals one. The sector and cut terms in the paper still apply.

## Work and limits

| Scope | Original terminal corner comparisons | Direct terminal corner comparisons |
|---|---:|---:|
| Theorem at 0.800 and 1.000 together | 1,275,280 | 81,076 |
| All 56 caps | 2,009,036 | 2,244,540 |

The first row saves 93.6% of **this comparison count**. It excludes hydraulic preprocessing, thermal witness checking, the U8 calculation and any repeated verification. No elapsed-time or end-to-end speedup is implied. The original sweep uses fewer comparisons to produce the whole table.

The 0.08323 K and 1.060978 K margins separate the design targets. They cannot be spent freely while preserving the theorem's stronger numerical conclusions. Dropping the second floor direction still rules out both targets, but gives only the weaker published 15.62865 and 13.48855 K certificates. The full stated floors and all 56 rows are retained here.

## Provenance and reuse

The two new programs were checked locally against the original corrected files. No flow simulation or witness optimization was performed. OpenAI ChatGPT and Codex contributed to mathematical reasoning, verification code and writing. No external peer review or independent human verification is claimed. The discrepancy between the two separate U8 simulations remains unresolved.

Use `tectonic -C --untrusted direct.tex` with the required packages cached, or XeLaTeX with shell escape disabled. The note, source, instructions and results use [CC BY 4.0](LICENSE.md). The programs use the [MIT notice](LICENSE.md#mit-license) with the same project credit as the other verification programs.
