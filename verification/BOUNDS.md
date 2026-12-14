# All 56 closed hydraulic caps

[Machine-readable CSV](bounds.csv) · [Original transcript](example.txt) · [Proof, Sections 7–10](paper.pdf) · [Reproduction](README.md) · [Rational detail](cap_details.json)

The first column is a dimensionless upper bound on the ratio of core hydraulic power to U8. With equal total flow in each comparison this is also the pressure-drop ratio. No value is an absolute pressure in pascals. The second column bounds the mean rise over the heated base at the uniform fourth load. The third bounds the maximum of the five paired mean ratios. Both are **lower** bounds on every admissible design at or below the indicated cap, with no restriction on the peak ratio.

**How to use a row.** For a cap of 0.800 the fourth-load mean must be at least 15.67240385606 K and the worst mean ratio at least 1.00534153171. A claim of unchanged or lower mean rise is excluded. The converse is not true. A point above both floors need not be feasible. For an intermediate cap use the first listed cap at least as large. Do not interpolate, round a cap downward or extrapolate beyond the listed domain. Use the upper end of a power-ratio uncertainty interval if it is covered.

These are consecutive lines of the main checker output, preserved as decimal strings. The checker rounds each lower column downward independently from the underlying calculation. The ratio column uses the reference ceiling from the full checker. Dividing the already rounded columns or substituting the looser 15.58914 K headline value may change the last digits. The theorem uses deliberate extra slack.

| Power ratio at most | Uniform mean at least (K) | Worst mean ratio at least |
|---:|---:|---:|
| 0.390 | 24.96386315865 | 1.60136304908 |
| 0.400 | 24.17356255503 | 1.55066744254 |
| 0.425 | 22.88397517569 | 1.46794396482 |
| 0.450 | 21.93341633558 | 1.40696823391 |
| 0.475 | 21.09981013409 | 1.35349469257 |
| 0.500 | 20.41309541681 | 1.30944383528 |
| 0.525 | 19.82686522939 | 1.27183878375 |
| 0.550 | 19.32581011470 | 1.23969747849 |
| 0.575 | 18.85951566521 | 1.20978597414 |
| 0.600 | 18.42510638453 | 1.18191981553 |
| 0.625 | 18.01737339140 | 1.15576486728 |
| 0.650 | 17.63283036297 | 1.13109749138 |
| 0.680 | 17.19153605240 | 1.10278967707 |
| 0.700 | 16.92131852853 | 1.08545596733 |
| 0.720 | 16.65594768201 | 1.06843315859 |
| 0.750 | 16.27629726162 | 1.04407963002 |
| 0.775 | 15.97397824608 | 1.02468669803 |
| 0.790 | 15.79944881632 | 1.01349111592 |
| 0.800 | 15.67240385606 | 1.00534153171 |
| 0.805 | 15.61904796806 | 1.00191889848 |
| 0.806 | 15.60408309679 | 1.00095894322 |
| 0.807 | 15.59651720529 | 1.00047361212 |
| 0.808 | 15.58448020794 | 0.99970147190 |
| 0.810 | 15.56046210608 | 0.99816077683 |
| 0.815 | 15.49927387758 | 0.99423572054 |
| 0.820 | 15.44001485500 | 0.99043441750 |
| 0.830 | 15.31126783790 | 0.98217565103 |
| 0.850 | 15.09310736009 | 0.96818125739 |
| 0.875 | 14.81549926899 | 0.95037346312 |
| 0.900 | 14.54550836170 | 0.93305429021 |
| 0.925 | 14.28121200516 | 0.91610040705 |
| 0.950 | 14.02650701577 | 0.89976178366 |
| 0.975 | 13.77581559776 | 0.88368061982 |
| 1.000 | 13.53229623274 | 0.86805952342 |
| 1.025 | 13.29595883929 | 0.85289913071 |
| 1.050 | 13.06448585520 | 0.83805077647 |
| 1.075 | 12.83872259313 | 0.82356868515 |
| 1.100 | 12.61830696122 | 0.80942962959 |
| 1.110 | 12.53481020628 | 0.80407354278 |
| 1.115 | 12.49163987136 | 0.80130428473 |
| 1.120 | 12.44854115556 | 0.79853962084 |
| 1.150 | 12.19315711433 | 0.78215743815 |
| 1.175 | 11.98804322393 | 0.76899994714 |
| 1.200 | 11.78681915035 | 0.75609197717 |
| 1.250 | 11.39749638017 | 0.73111799400 |
| 1.300 | 11.02555765123 | 0.70725914919 |
| 1.400 | 10.31791994067 | 0.66186613952 |
| 1.500 | 9.67302660676 | 0.62049800875 |
| 1.600 | 9.07896581226 | 0.58239064536 |
| 1.800 | 8.02703036892 | 0.51491188463 |
| 2.000 | 7.13833420976 | 0.45790447427 |
| 2.400 | 5.70265882295 | 0.36580985332 |
| 3.000 | 4.33926235201 | 0.27835172571 |
| 3.500 | 3.56567422951 | 0.22872817880 |
| 4.000 | 2.99027371090 | 0.19181782069 |
| 4.700 | 2.38744586807 | 0.15314807530 |

## Reconstruct a row

The slopes for each interval are the `PRICES` literals in `run.py`. Cap units are thousandths and slope units are 10⁻⁸. Each interval has a local minimum over counts after the corner maximization. Each closed cap takes the least bound over all intervals through that cap. `cap_details.json` reports the exact metal terms, floor by count and the successive reductions.

* `raw_ranges` and `rounded_ranges` count boxes retained for the individual interval before and after outward expansion.
* `maximizing_corner_line_1based` identifies a line in the headerless `corners.csv` for that interval. `intercept` is an exact rational number.
* `limiting_segment_milli` identifies the interval supplying the cumulative bound. `limiting_count` describes an extremum of the relaxed calculation. No actual device is asserted to attain it.
* The two entries with an unfiltered diagnostic retain the same slopes while dropping pressure compatibility for one interval. This is a sensitivity illustration. Do not use these diagnostic values as the displayed cumulative bounds.

The supplementary rational check assumes the supplied corner enclosures. The primary program regenerates them from the witness and reports their digest. Read [the review notes](REVIEW.md) before applying the table to a different model.
