# Numerical observations and mathematical limits

## Unresolved discrepancy at the inlet

The same eight-channel reference (U8) with uniform heating (C4) is solved on the same grid lines. The reported temperatures are **estimates of the mean rise on the heated face**. Heat rates are scaled from a half pitch to the full 32 W plate. The field is steady and axial conduction is retained.

| Half-pitch cells | Free vertex unknowns | Cell mean, K | Vertex mean, K | Cell inlet loss, W | Vertex inlet loss, W |
|---:|---:|---:|---:|---:|---:|
| 1,056 | 1,400 | 16.70716 | 11.03426 | 0.01056 | 8.79604 |
| 8,064 | 9,347 | 17.02043 | 11.45548 | 0.02326 | 8.91388 |
| 64,512 | 69,550 | 17.08595 | 11.78336 | 0.04346 | 8.51339 |

On the finest grid the estimated means are **5.30259 K apart**. Both full-plate heat imbalances were below $10^{-9}$ W. Conductive loss through the liquid inlet plus advective outlet heat balances the input. Zero temperature rise there does not require zero conductive heat flux.

The cell-centred method enforces the inlet temperature through a half-cell resistance. The vertex method fixes wetted inlet nodes, including those shared with the metal at the rim, and recovers heat loss from the constrained equations. Material interfaces and temperature sampling are discretized differently. The very different inlet reactions make the inlet and its edge a priority for diagnosis. **No unique cause, convergence rate or correct numerical temperature has been established.** No correction or averaging of the two answers is justified. The [coarse-grid checks](REGRESSION.md) validate implementation consistency within each scheme.

## Computer-assisted mathematical bounds

The [proof](../verification/paper.pdf) covers the [specified model](pilot/MODEL.md). Its [witnesses and standalone programs](../verification/README.md) permit a separate check of the following inequalities and [all 56 cap bounds](../verification/bounds.csv). The originating project replayed the main certificate. No external peer review or independent human verification is claimed. These bounds were derived independently of the numerical examples.

1. The true U8 mean under C4 is at most **15.58914 K**.
2. At hydraulic ratio at most 0.8, every admissible design has C4 mean at least **15.67237 K**.
3. At hydraulic ratio at most one, every admissible design has C4 mean at least **13.53229 K**.

U8 has hydraulic ratio exactly one. Combining 1 and 3 puts its true C4 mean in $[13.53229,15.58914]$ K. An estimate $t$ for this quantity has absolute error at least

$$\max(0,\;13.53229-t,\;t-15.58914).$$

Using unrounded outputs, the cell estimate misses by at least 1.4968 K and the vertex estimate by at least 1.7489 K on the finest grid. If a claimed error interval is disjoint from the necessary interval, check the model match, numerical claim and proof premises. Overlap is inconclusive. The interval is too broad to select a winner.

The same premises exclude two design targets for **one plate under all five fixed-flow loads**. The C4 mean restriction alone is sufficient.

| Target | Necessary C4 mean | Separation |
|---|---:|---:|
| A. Reduce pumping power by at least 20% without increasing either temperature metric | At most 15.58914 K | $15.67237-15.58914=0.08323$ K |
| B. Reduce both temperature metrics by at least 20% without increasing hydraulic power | At most $0.8(15.58914)=12.471312$ K | $13.53229-12.471312=1.060978$ K |

These are conditional deductions for the exact ideal channel model. Neither conclusion determines the full attainable frontier or applies automatically to real cold plates, other geometries, developing inlet flow, headers, contact layers or pump systems.

## Mesh sensitivity in design search

An increase of 0.000001 mm in every U8 width, at fixed area, moves the example mesher from two to three cells across each passage at its 0.60 mm spacing ceiling. A numerical optimizer can mistake this for an improvement. The control comparison holds geometry fixed and changes only the mesh. All three ratios below are paired across the five loads.

| Comparison | Mean ratio | Peak ratio | Power ratio |
|---|---:|---:|---:|
| Wider versus U8, three versus two cells | 0.9538522 | 0.9703868 | 1.0000004 |
| Both on two cells | 0.9999997 | 0.9999997 | 1.0000004 |
| Both on three cells | 0.9999998 | 0.9999998 | 1.0000004 |
| U8 versus itself, three versus two cells | 0.9538524 | 0.9703870 | 1.0000000 |

With counts matched, the apparent mean improvement falls from approximately 4.615% to below 0.000033%. This is a numerical observation from the example mesher. No physical improvement has been measured.

## Relevance to manufacturers

Before ranking candidate designs, record what area and temperature each simulation reports, the pressure measurement planes, the imposed flow variable, the wetted and dry inlet conditions, and how the mesh changes between designs. Compare like quantities on matched meshes. A simulated area-mean base rise is different from a measured case temperature at a sensor. Core hydraulic power excludes the rest of the flow circuit. Keep product characterization, measured uncertainty and qualification separate from this solver check.
