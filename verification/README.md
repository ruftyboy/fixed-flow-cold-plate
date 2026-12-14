# Fixed-flow cold plate | Reproduction guide

[Complete paper](paper.pdf) · [Exact problem](problem.txt) · [Corrections and evidence](REVIEW.md) · [All 56 bounds](BOUNDS.md) · [CSV](bounds.csv) · [Reuse](LICENSE.md)

This directory is self-contained once the runtime and NumPy are available. The [written proof](paper.pdf) and the finite checks are both necessary. This study used extensive AI assistance from OpenAI ChatGPT and Codex. There has been no external peer review or independent human verification. Two subsequent simulations disagree with the continuum interval. Their unresolved discrepancy is described in [REVIEW.md](REVIEW.md). Neither is a verification input.

## What is proved

Read `problem.txt` for the exact local challenge and `paper.pdf` for the analytical proof. All five loads act on one geometry, with a different common pressure adjusted to each required flow. The numerical certificate uses only the necessary uniform-load mean test. It excludes both requested 20% changes even if the peak constraint is removed. It neither finds an improved device nor proves the eight-duct reference optimal.

| Hydraulic power cap | Uniform mean required of any admissible design | Largest permitted uniform mean under the target |
|---:|---:|---:|
| 0.80 | at least 15.67237 K | 15.58914 K |
| 1.00 | at least 13.53229 K | 12.471312 K |

The U8 mean upper is 15.58914 K. Use the same reference load in both denominators. A design failing the mean condition in one load cannot pass a maximum-over-loads test. The additional output `decision_factor_interval 1001/1000 5/4` encloses the scalar infimum defined in Section 10. Bounds in `example.txt` are one-sided estimates, never simulated candidate measurements.

## Inspect file integrity

Check the archive against the published SHA-256 from a source you trust. For an extracted set of files, compare each entry in `SHA256SUMS`. On Linux, run `sha256sum -c SHA256SUMS`. In Windows PowerShell, from the folder containing `SHA256SUMS`, use the following.

~~~powershell
Get-Content -LiteralPath .\SHA256SUMS | ForEach-Object {
    $expected, $file = $_ -split '  ', 2
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $file).Hash -ne $expected) {
        throw "Digest mismatch for $file"
    }
}
~~~

Do not open or execute an untrusted program solely because it matches a manifest distributed with it. An integrity check and a mathematical check answer different questions.

## Run the full proof check

1. Extract the verification ZIP into a new local folder, or open `verification` in the complete repository. Keep the filenames and binary stream unchanged. Before executing received code, review the source and verify the externally supplied digest of the ZIP. `SHA256SUMS` also lists all individual files except itself. The manifest detects damage. A trusted external digest is needed to authenticate its origin.
2. Use 64-bit CPython 3.12 with the standard `lzma` module and NumPy. The saved full replay with corner digest used CPython 3.12.16 and NumPy 2.3.5 on 64-bit Windows. Use that combination to compare the transcript. No other package is required. If needed, create a local virtual environment using a trusted Python installation. For a strict offline setup supply a matching trusted NumPy wheel in a separate folder. No dependency or executable is bundled.
3. In a terminal opened in the folder containing `run.py`, use one of the following sets of commands. With a suitable existing environment only the two verification commands are needed. Do not use Python's `-O` or `-OO` options. No network connection, administrative privileges, external solver or files from a previous study are required by the checkers.

### Existing environment

~~~text
python -I -B run.py
python -I -B -S check_reduction.py
~~~

### Optional clean environment on Windows, using an offline wheel folder

~~~powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-index --find-links ..\wheels numpy==2.3.5
.\.venv\Scripts\python.exe -I -B run.py
.\.venv\Scripts\python.exe -I -B -S check_reduction.py
~~~

### Optional clean environment on Unix-like systems

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install --no-index --find-links ../wheels numpy==2.3.5
.venv/bin/python -I -B run.py
.venv/bin/python -I -B -S check_reduction.py
~~~

The Unix commands describe the equivalent setup. This packet has not been validated on every platform. Keep default IEEE binary64 round-to-nearest, gradual underflow and ordinary binary64 dot-product arithmetic. Avoid compiler fast-math, reduced-precision contractions and flush-to-zero. The paper states the arithmetic assumptions. The checker performs some environmental assertions. They cannot detect every violation of that contract.

Allow several minutes and a few GiB of available memory for the main run. Progress appears on standard error every 25 aspect segments. The full check reads only `witness.xz` alongside `run.py`, prints a reference ledger and 56 cap bounds, and writes no results on disk. A successful run must return exit code zero and end with

~~~text
PASS - both target sets excluded
~~~

Any exception, failed assertion, missing data, partial output or interruption means the run is inconclusive. The SHA-256 of the required numerical witness is `75800e93fe928bf249695d880122479924030c50f49d9ddb2a9de75461d67a8b`. The transcript is provided for inspection only. Neither program trusts a previous success message.

## Cross-check the reduction

`check_reduction.py` uses only the Python standard library. It reads four literal integer lists from `run.py` without executing the file. It independently reconstructs the section partition and common-wall integrals. It checks all 42,620 corner rows, recomputes feasible pressure ranges and the 56 rational price bounds, and maximizes each denominator over the two extreme duct counts. The latter is valid for its simpler count-independent floor estimate. It also checks the final U8 sum by isolating and squaring a positive radical in the outward ledger. It does not derive the ledger or prove the PDE bounds.

Look for `CONDITIONAL PASS` and compare `corners_sha256` with `regenerated_corners_sha256` from the full run. In the packaged reference environment both are

~~~text
b9f71bf3cfef68e9205482ff66ca34e2c9f64bf63d48ae2ca63574e4748ba00c
~~~

The second route proves the strict decisions from the more conservative 15.62865 K and 13.48855 K lower bounds. A different floating-point reduction order can change low digits or the hash of the 11-decimal corner bounds. A hash mismatch means the two checks have not been linked on that system. Investigate it or use the pinned environment. Do not waive a failed assertion or describe mismatched tables as identical.

## Check all 56 uniform-mean floors

An optional additional calculation uses only Python's standard library. Run from this directory after linking the full checker to the supplied corners.

~~~text
python -I -B -S check_caps.py
~~~

It reads the literal knots, trace and prices in `run.py` without executing that file. Starting from `corners.csv`, it integrates the metal and floor terms, filters pressure ranges by integer comparisons, considers every allowed count, takes the cumulative minimum and compares all 56 downward-rounded temperatures to `example.txt`. It checks the detailed rational record in `cap_details.json`. The expected last line is `CONDITIONAL PASS - 56 uniform mean bounds match the rational reduction.` Its scope is the uniform-mean column. The full checker supplies the U8 ceiling and the ratio column.

The mathematical loop matched the saved 56 rows in the original audit. Only its file access and reporting were adapted to this standalone folder. This adaptation was checked statically and has not been rerun. The main and short checkers above retain their original bytes. Neither conditional checker independently proves the continuum inequalities.

## Map from the paper to the code

| Paper | Routines or data |
|---|---|
| Sections 2–3 | `problem.txt`, `main` and the last scalar comparisons |
| Sections 5–6 | `constants`, `floor_probe`, `axial`, `sidework`, `section_values`, `rows` |
| Section 7 | `shape`, `product_mass`, `interp`, `gridbound`, `inputs`, `block`, `usage`, `bound` |
| Section 8 | `duct`, `surrogate`, `fluid`, `theta`, `stream`, `jumps`, `flux`, `verify` |
| Section 9 | `B`, `sinpi`, `negexp`, `literal_product` and rational comparisons |
| Section 10 | `example.txt`, `corners.csv` and `check_reduction.py` |

The interval width in `literal_product` includes the product of both input widths. In `section_values` the aspect interpolation factor multiplies the full corrected water cost. In `flux` the backward sweep preserves the wet axial jump. These details matter to independent implementations.

## Reconstruct the data independently

`corners.csv` is plain ASCII without a header, six integers per row, LF line endings. In each block take ascending area intervals, four rows per box in the order (low aspect, low area), (low aspect, high area), (high aspect, low area), (high aspect, high area). Columns are area in millionths of a square millimetre, lower and upper hydraulic integrals in units of 10^-11 mm^4, then the three cost coefficients in units of 10^-11 W/K. The cap is dimensionless. Section 7 defines each inequality. The full run regenerates all entries without opening this file.

`witness.xz` is one XZ stream with no paths, executable code, object serialization or stored temperature verdict. It is read sequentially. For a block of n scalars, read 8n bytes as eight consecutive planes of n bytes. Assemble scalar j by taking byte j from each plane, least significant plane first. Interpret each resulting 64-bit word as a little-endian signed integer or binary64 number as specified below. Use C row-major order.

| Order | Type | Shape and meaning |
|---:|---|---|
| 1–3 | integer | coordinate vectors of lengths 141, 71, 40 in y, z, x order, nanometres |
| 4 | binary64 | 141 × 71 × 40 regular trial samples |
| 5 | binary64 | one rim amplitude |
| 6 | binary64 | 47 × 26 wet outlet comparison |
| 7 | binary64 | 280 × 140 × 78 polynomial-current proposal coefficients |
| 8 | binary64 | three stream amplitudes |
| Next, twice per nonempty block | integer | one vector of n return numerators, then n × 33 × 126 differenced liquid coefficients |

The first 192 integers in `CUTS` select the 191 ordered aspect intervals, each with long direction horizontal first and vertical second. Apply Section 7's area partition to determine n, skipping an empty orientation. For the liquid coefficient block only, take inclusive cumulative sums down the box axis, then the knot axis, and repeat both once. Start each block at zero. Divide by 2^36. The last coordinate runs through 14 odd long-axis modes with 9 odd short-axis modes inside each. The return numerators use 2^18. The primary checker validates the dimensions, bit ranges, EOF, cuts, balancing allowances and cover. Knot and wall denominators are 2^32 and 2^30. `PRICES` gives integer cap thousandths and two slopes in units of 10^-8.

All numerical fields are comparison witnesses. The proof does not assume that a search found an optimum or that a numerical PDE solution converged. Reproduction here means independently checking the supplied witnesses and the written argument. No search history is needed. The supplied fields are tested against the equations and error allowances.
