# Changelog

All notable changes to this benchmark repository are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [1.2.0] — 2026-12-26

Function values change in the 38 problems of `CENTRE_SHIFT.csv`. Results computed
with 1.1.x on them are not comparable. The other 70 problems do not change.

### Changed
- **Position of the optimum.** In 1.1.x all the positions of `CENTRE_SHIFT.csv` were
  multiples of 1/64, so a solver that samples dyadic points could hit the optimum
  exactly. They now follow a fixed deterministic rule in [0.2, 0.8] of the
  box, which uses no information about any solver. None is closer than 0.005
  to the centre or to a fraction with denominator up to 6. The Pareto fronts do
  not change.
- **OKA2, SK2, VU2, lovison3, lovison4** are now shifted too: at one end of the
  front, a variable was at the middle or at another multiple of 1/64 of its interval.

### Added
- `KNOT_DISTANCES.csv`: distance of each position to the centre, to the limits, to
  simple fractions and to the grids of 1/64, 1/128, 1/256, 1/1024, 1/100, 1/81 and
  1/243.
- README: section "Position of the optimum", with the problems whose optimum is at a
  limit of the box.

## [1.1.1] — 2026-12-25

Only WFG1 changes: the base problem and its eight continuous and eight mixed
files. Every other file returns the same values as 1.1.0.

### Fixed (functions)
- **WFG1**: the exact front could not be reached. The distance variables are at
  their optimum at 0.35 of their interval, a value that rounding misses by about
  1e-16, and the following power of 0.02 turned that error into an excess of 0.1
  to 0.24 in the three objectives: (0.11, 0.11, 6.11), for example, instead of
  (0, 0, 6). A distance variable within 4 eps of its optimum is now taken to be at
  the optimum. Elsewhere the values are the same as in 1.1.0.

### Fixed (descriptions)
- `problems_mixed/README.md`: WFG1 to WFG9 added to the list of mixed problems
  whose discrete values do not contain the continuous optimum, so that the
  continuous front cannot be reached. The files are unchanged in this respect.

## [1.1.0] — 2026-12-25

Function values change with respect to 1.0.0 in the problems listed under
"Changed" and "Fixed (functions)". Results computed with 1.0.0 on them are not
comparable. All other problems return the same values as 1.0.0.

### Changed
- **The centre of the box is no longer Pareto optimal in any problem.** In 33
  problems (`CENTRE_SHIFT.csv`), continuous and mixed, under every strategy, the
  working coordinates are now mapped to the original ones by an increasing
  piecewise-affine bijection per variable. The Pareto front is unchanged. In the
  mixed files the discrete values shown to the algorithm move with the map and
  the categorical embeddings do not change, so the reachable original points are
  the same; `PB.x_anchor` and `PB.anchors_set` are updated. In the DTLZ1-DTLZ4
  family only the distance variables are shifted, and in ZDT4 and L1ZDT4 all but
  x1. ZLT1 is included because the centre was optimal in its mixed form.

### Fixed (functions)
- **WFG2, WFG3, WFG6, WFG9**: the `r_nonsep` reduction compared each element
  with itself instead of the next one (cyclically).
- **DTLZ4, DTLZ4n2**: the power alpha = 100 entered the distance function g; it
  now applies to the position variables only.
- **WFG1**: complex values were returned when a distance variable was at its
  optimum (0.35 of its interval), because `b_flat` rounded to -1.1e-16 before a
  power of 0.02. `b_flat` is now evaluated by intervals and limited to [0,1].
  Away from the optimum the values change only by rounding.

### Removed
- Five stray files that duplicated regular instances:
  `DPAM1_mix_het`, `DPAM1_mix_progresive`, `DTLZ4_mix_extreme`,
  `DPAM1_het_progressive` and `DTLZ2_het_progressive`.
- Empty `.gitkeep` files.

### Fixed (descriptions)
- **Pareto set** (`info.ps_expression`): DTLZ5, DTLZ5n2, DTLZ6,
  DTLZ6n2, Deb41, Deb213, Deb512a, Deb512b, Deb512c, Deb521a, Deb53, Fonseca,
  Sch1; added for SSFYY2.
- **Pareto front** (`pf_type`, `pf_expression`): DTLZ6 and DTLZ6n2 are
  disconnected (DTLZ7 in Deb et al. 2001/2005), not degenerate or circular; Sch1
  and SSFYY2 are disconnected; Deb53 is connected and concave; Deb512a/c are
  convex, Deb512b and Deb521a concave; the quarter circles DTLZ2n2, DTLZ3n2,
  DTLZ4n2 and DTLZ5n2 are concave. Explicit expressions for DTLZ5, Deb41,
  Deb213, Fonseca and MOP2.
- **Fonseca, MOP2**: the front is concave in the middle and convex near its two
  ends (`pf_type = 'mixed'`), not concave everywhere.
- **L2ZDT1-4, L2ZDT6, L3ZDT1-4, L3ZDT6** (`info.pareto_note`): the note expected
  the front of the ZDT problem. Inside the box only its point (0,1) is reached.
- **CL1** (`info.pareto_note`): the problem has bounds only; it was called
  constrained.
- **DPAM1**, continuous `progressive_1e6`: `scale_factors` and `contrast_ratio`
  now show the factor applied to x7 (0.001667, not 0.001), which is raised to keep
  a minimum width of 1e-3. The bounds are the same as in 1.0.0.
- Header line "Effective contrast ratio": it is the ratio of the scale factors,
  not of the ranges, which also depend on the original bounds.
- `spatial_thermal`: the READMEs now say that kappa = 9e4 is the square of the
  scale ratio, which is 300.
- **Ideal/nadir points**: DTLZ5, DTLZ6, DTLZ6n2, Deb41, Deb213, Sch1, Fonseca,
  MOP2, ZDT6; added for Deb53 and SSFYY2.
- **`info.reference_point_default`**: DTLZ6, DTLZ6n2, Deb41 and Sch1 only. The
  previous points did not bound the front, so hypervolumes computed with them
  are not valid (zero for DTLZ6 and DTLZ6n2).
- The mixed files carry the same corrections in `PB.pf_type`, `PB.ideal_point`
  and `PB.nadir_point`.

- **READMEs**: the base problems only evaluate `F = <problem>(x)` (the `info` and
  `'bounds'` calls were never available there); discrete variables take numeric
  values, not labels; `add_strategy` takes the name without the kappa suffix;
  removed the reference to six flagged pairs in `problems_mixed/INDEX.txt`.

- **CAM1, MOP6**: same function and box as Deb213 and Deb513, but the front was
  given as unknown. They now carry the same Pareto information.
- **Header comments**: journal name (*IEEE Transactions on Evolutionary
  Computation*), "Van Veldhuizen's test suite", year of Kursawe (1991), and a line
  about an output `c` that does not exist.
- Comments that were in Portuguese are now in English.
- **Path helpers and READMEs**: the strategy folders have files with the same
  names, so after `add_all_strategies` only the last one is visible. The texts now
  say so and recommend one strategy at a time.

### Added
- README section on the two repeated pairs, CAM1 = Deb213 and MOP6 = Deb513.
- `problems/INDEX.txt`: list of the 108 base problems with n and m.
- README warning: use the scaled suites, not `problems/`, to compare algorithms.
- Header note that the Pareto set is given in the original coordinates
  `x_orig`, not in the scaled working coordinates.
- README notes on the DTLZ numbering and on the mixed instances.

## [1.0.0] — 2026-05-29

First publicly citable release, accompanying the DMS-SI-Mix manuscript.

### Added
- **`problems/`** — the 108 base multiobjective problems (MATLAB conversions
  of the original DMS AMPL formulations), provided for provenance; the scaled
  suites are derived from these.
- **`problems_continuous/`** — continuous heterogeneous-scale suite:
  108 problems × 8 scaling strategies (864 self-contained problem files).
- **`problems_mixed/`** — mixed-variable heterogeneous suite:
  108 problems × 8 scaling strategies (864 self-contained problem files),
  with continuous, ordered-discrete, and categorical coordinates.
- Eight scaling strategies in both suites: `baseline` (kappa = 1),
  `moderate` (1e4), `progressive` (1e6), `extreme` (1e8),
  `spatial_thermal` (≈9e4), `sobol_oscillatory` (1e6),
  `sobol_digit_oscillatory` (1e6), `halton_oscillatory` (1e6).
- Per-suite `INDEX.txt`, `add_strategy.m`, and `add_all_strategies.m`
  path helpers.
- `CITATION.cff` and dual licensing (MIT for code, CC-BY 4.0 for docs).

### Notes
- All scaled problem files are self-contained: each embeds its original
  problem definition and requires no external generation utilities at runtime.
- The base problems are provided in `problems/`; the scaling and
  type-conversion pipeline that produces the per-strategy instances is not
  distributed, only its output is.
