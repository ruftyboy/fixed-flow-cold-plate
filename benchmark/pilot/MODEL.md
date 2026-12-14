# Fixed-flow cold plate · version 0

Standalone numerical model. All lengths displayed in millimetres must be converted to metres for the SI equations. The input file is [case.json](case.json). Coordinates increase from left to right, downstream, and from the heated base into the plate.

## Geometry

The plate is $(0,24)\times(0,24)\times(0,1.85)$ mm. Choose one geometry for all loads. It contains $5\le n\le14$ straight, parallel, rectangular water ducts, each occupying

$$[x_i-w_i/2,x_i+w_i/2]\times(0,24)\times[1.55-d_i,1.55]\ \mathrm{mm}.$$

Order by $x_i$. Width $w_i\ge0.55$ mm, depth $0.42\le d_i\le1.20$ mm, adjacent clear gap at least 0.45 mm, clearance to both exterior x-walls at least 0.225 mm. Require $\sum_i w_i d_i=8.64$ mm² exactly. All remaining material is aluminium. Reference U8 has eight widths 1.20 mm, depths 0.90 mm and centres $1.5+3j$ mm for $0\le j<8$.

## Steady developed flow and heat transport

On each water rectangle solve $-\mu\Delta_{xz}u_y=\Delta p/L$ with zero wall velocity. Use $L=0.024$ m, $\mu=0.000890$ Pa s. Velocity has only an axial component and vanishes in metal. Adjust the common pressure drop for each load so the integral of velocity over all water sections is its specified $Q$. Hydraulic power is $P=Q\,\Delta p$. Convert L/min to m³/s by dividing by 60,000. Do not prescribe equal branch flow for unequal conductances. Do not add headers, entrance pressure losses, buoyancy or pump efficiency.

Let $\theta$ be temperature rise from inlet. Solve in conservative form
$$\nabla\cdot(-k\nabla\theta+\rho c_p\mathbf{u}\theta)=0.$$
Use $k=167$ W/(m K) in metal and $0.607$ W/(m K) in water. Set $\rho=997$ kg/m³ and $c_p=4182$ J/(kg K). Keep axial conduction in both media. Temperature and normal conductive heat flux are continuous across each metal-water interface. Impose zero rise only on water at $y=0$. All other exterior surfaces have zero normal conductive flux, except the base $z=0$. This includes the dry inlet plane and the liquid outlet. Heat is still advected out. Conductive flux can leave the liquid inlet even though the advective inlet flux is zero.

Write $A=(0.024)^2$ m². Apply inward flux on the heated base
$$q=W[(1-f)/A+f g_x(x)g_y(y)].$$
Each $g_s$ is its specified Gaussian divided by its integral on $[0,0.024]$ m. Use standard deviations 2.8 mm across flow and 4 mm along flow. The outward conductive flux on the base is $-q$. The right total heat is $W$ even near an edge.

| Load | Q in L/min | W in watts | f | spot x in mm | spot y in mm |
|---|---:|---:|---:|---:|---:|
| C1 | 0.065 | 32 | 0.78 | 8.5 | 17 |
| C2 | 0.045 | 32 | 0.72 | 9.5 | 14 |
| C3 | 0.085 | 40 | 0.78 | 7.5 | 19 |
| C4 | 0.065 | 32 | 0 | 8.5 | 17 |
| C5 | 0.065 | 32 | 0.78 | 15.5 | 17 |

## Outputs and decisions

Let $M_j$ be the **area average on the entire heated face**, $H_j$ its maximum and $P_j$ the hydraulic power, all for load $j$. For any one metric $X$, report
$$ r_X=\max_{j=1,\ldots,5}\frac{X_j(\text{design})}{X_j(\text{U8})}.$$
Compute ratios within a load before taking the maximum. All three are minimized. The two closed target sets, in order (mean, peak, power), are A at $(1,1,0.8)$ and B at $(0.8,0.8,1)$. Determine what the evidence permits you to say about attainability. An optimizer returning no success gives no universal conclusion. Always report all three ratios for a design comparison. A single uniform run is only a solver test.

For C4 and U8 only, uniform forcing and reflection symmetry give an exact smaller problem. Use the strip from $x=0$ to $1.5$ mm with water from 0.9 to 1.5 mm horizontally and 0.65 to 1.55 mm vertically. Use zero normal heat flux on both symmetry planes. The plane through the duct centre has zero normal derivative of axial velocity, with reflection symmetry. Use one sixteenth of the heat and flow and the same head. Even reflection in successive centres and pitch boundaries extends the solution to the full weak problem. Uniqueness follows by testing the difference with itself. Positive conduction energy and a nonnegative advective outlet term force an inlet-zero constant. A general asymmetric plate lacks this reduction.

## Independent flow implementation

For $a=\max(w,d), b=\min(w,d)$, the integral of the rectangular solution of $-\Delta U=1$ with zero trace is
$$G_i=\frac{a b^3}{12}\left[1-\frac{192b}{a\pi^5}\sum_{n\ge1,\ n\ \mathrm{odd}}\frac{\tanh(n\pi a/(2b))}{n^5}\right].$$
Use consistent units. Multiply mm⁴ by $10^{-12}$ for m⁴. Then $G=\sum_iG_i$, $\Delta p=\mu LQ/G$, $Q_i=QG_i/G$, $r_P=G_{\rm U8}/G$. This follows by scaling the Poisson solution. The example uses 256 odd modes of the side-wall correction to the short-direction parabola. A second expansion in `crosscheck.py` separates both coordinates. No temperature data enter the flow calculation.

## Feasible continuous coordinates

`design_box.decode(n,t)` takes exactly $3n$ scalars in the closed unit interval. The real map covers the feasible set. An actual finite input represents just one rational example.

1. Interpolate total width $D$ between $\max(0.55n,8.64/1.2)$ and $\min(24-0.45n,8.64/0.42)$ with the first scalar.
2. Sort the next $n-1$ scalars as cuts of the unit interval. Distribute $D-0.55n$ by the resulting lengths, adding 0.55 mm per duct. Sort the next $n$ cuts and distribute the remaining span $24-0.45n-D$ among the $n+1$ clearances, in addition to their minima.
3. For the last $n$ coordinates $v_i$, set $\bar v=\sum w_i v_i/D$, $\bar d=8.64/D$ and $d_i=\bar d+s(1.20-0.42)(v_i-\bar v)$. Choose the largest $s\in[0,1]$ satisfying all depth limits.

The offsets sum to zero after weighting by width, so the exact area is preserved. The computed width range makes $s=0$ feasible. Conversely, use the actual total width, cumulative excess widths and gaps, and $v_i=(d_i-0.42)/0.78$ of any admissible plate. They reproduce it with $s=1$. At zero slack any cuts work. This gives a right inverse, implemented by `encode`. The coordinates are many-to-one and nonsmooth. Uniform coordinates produce a nonuniform design distribution. Give competing optimizers the same decoder, count budget and initial data, or state any advantage separately.

## Resolution and report contract

The example uses spacing ceilings $(\Delta x,\Delta z)$ in mm and a downstream count of $(1.00,0.35,16)$, $(0.60,0.23,32)$ or $(0.40,0.16,48)$. Split each exact material segment separately using the ceiling of its length divided by the spacing. The example rejects adjacent distinct knots closer than $10^{-6}$ mm or more than 72,000 cells. These failures limit this implementation only. The physical geometry remains eligible. The uniform half-pitch examples use separate grids. Their control volumes are described in [TASKS.md](TASKS.md).

At internal faces the example uses resistances in series and axial upwind transport. Cell-centred face values use the base heat flux and the adjacent half-cell resistance. The reported peak is a maximum of discrete face estimates. Neither this maximum nor the integral average is a certified continuum quantity. The exact weak heat budget is $W = \int_{y=L}\rho c_p u_y\theta\,dA + \int_{\text{wet inlet}}(-k\nabla\theta)\cdot n\,dA$.

A replacement solver may emit a single UTF-8 JSON object under 1 MiB. All keys below are required. No extra fields except the specified balance object. Include uncertainty and convergence studies as a separate log. The example command in the README produces a complete instance.

| Field | Format |
|---|---|
| `case_sha256` | `fc3d211080fed2969dc18321ba588f30222c6bc111bf8a4d81ffaf7a65ee88df`, SHA-256 of case.json parsed and re-encoded as compact sorted ASCII JSON |
| `kind` | `finite_estimates` |
| `ducts_mm` | One array of triples. Prefer decimal or fraction strings. No automatic repairs. |
| `solver` and `resolution` | Printable descriptions up to 240 characters each. Identify version and meshes. |
| `candidate` and `U8` | Each maps C1 through C5 to JSON numbers `mean_K`, `peak_K` and `power_W`. Rise in K. Hydraulic power in W. |
| `ratios` | Three JSON numbers `r_mean`, `r_peak` and `r_power`. Keep enough digits for recomputation. |
| optional `balance` within a load | Numbers `applied_W`, `advective_out_W`, `inlet_conduction_out_W`, `imbalance_W` and `local_residual_max_W`. Imbalance is applied minus both outputs. |

Changes to geometry family, wall clearance, liquid area, boundary conditions, material properties or flow control define a different problem. Save such work under a different model identifier. The reference conclusions do not transfer automatically.
