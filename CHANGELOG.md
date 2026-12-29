# Changelog

All notable changes to this benchmark repository are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [1.3.0] — 2026-12-29

Two problems are removed. No objective function value changes in the other 106: objective
values computed with 1.2.0 on them remain valid. The ideal or nadir point changes in ten mixed
problems (see below), so indicators or normalised values computed with those points must be
computed again.

### Removed
- **Deb213**: it was the same function on the same box as CAM1, and not the problem of
  Section 4.1 of Deb (1999), which is Deb41. In the mixed suite its categorical values
  were not those of CAM1.
- **DG02**: its two objectives do not conflict; both are minimal at x = 0.

Neither belongs to the 100 problems of the original Direct Multisearch study.

### Fixed (descriptions)
- README, optima at a fixed decimal fraction: TKLY1 is at approximately 0.1000012, and
  has a second local minimum near 0.9. CAM2, Deb41 and I2 were missing. WFG3
  also has Pareto optimal points where the distance variables are not at 0.35.
- README, optima at a limit of the box: in ex005 it is x1 or x2, not always x2. The
  front of L2ZDT6 and L3ZDT6 is a single point, at x = 0. L2ZDT1, L2ZDT3, L3ZDT1 and
  L3ZDT3 have no variable that is always at a limit.
- READMEs: the contrast reached is often far below kappa. There is now a table.
- READMEs: the problems with n = 1 are not mixed, also in `problems_mixed/`.
- `problems_mixed/README.md`: which mixed problems have the whole continuous front,
  part of it or none. WFG3 was wrongly listed among those with none.
- `problems_mixed/README.md` and headers: in 56 mixed problems the eight strategies are the
  same problem.
- `info.pareto_note` (continuous suite): in the problems whose front is not given the texts
  said that no analytical front exists or is documented; they now only say that it is not
  given.
- README: the 100 problems of the original Direct Multisearch study and the six
  additional ones are now told apart. All were said to be of that study. The header of
  DTLZ1_4, DTLZ1_5, DTLZ3_4 and DTLZ3_5 gave the origin and date of the others, and the
  header of CAM1 and CAM2 did not cite the article that describes them and said that
  they had several authors.
- README: section on the selection of problems for comparative studies (103 of the 106).
- `info.ps_expression` and `info.pf_expression` of ZDT3, Deb513 and MOP6 gave the whole
  curve, which has dominated parts. They now give the segments of the front, as does
  the text of DTLZ6, DTLZ6n2 and SSFYY2, with more digits. The nadir point of DTLZ6 and DTLZ6n2
  is corrected by 5e-11; their reference point does not change.
- Comments: the alternative formula of g in DTLZ1, DTLZ1_4, DTLZ1_5 and DTLZ1n2 lacked
  the cosine; the number of variables said to be recommended in DTLZ1_4, DTLZ1_5,
  DTLZ3_4 and DTLZ3_5 is replaced by the one used here; the shape function of WFG4 is
  not that of WFG1; the example number in Deb53 is removed; what L1ZDT4, L2ZDT1, L2ZDT2
  and L2ZDT3 return without input.
- References in the comments: Direct Multisearch is dated 2011; the Lovison problems
  point to the version of the preprint with the title cited, and to the published
  article; a stray brace is removed in L2ZDT6, L3ZDT1, L3ZDT2, L3ZDT3 and L3ZDT6; Deb53
  no longer says that the paper does not set the bounds.
- LICENSE: the `.csv`, `.txt` and `.cff` files had no licence. They are CC-BY 4.0,
  also in `CITATION.cff`.

### Added
- Continuous suite: front, Pareto set, ideal, nadir and reference points in 48 more
  problems, 84 in total, in the eight strategies: BK1, CAM2, CL1, DG01, DPAM1, ex005,
  I1 to I5, IKK1, IM1, Jin1 to Jin4, L1ZDT4, L2ZDT6, L3ZDT6, LE1, lovison1 to lovison3, LRS1,
  MHHM1, MHHM2, MLF1, MOP7, OKA1, OKA2, SK1, SP1, SSFYY1, TKLY1, VFM1, VU1, VU2,
  WFG1 to WFG9 and ZLT1.
- Continuous suite: `info.to_working` and `info.to_original`, to pass between the original
  coordinates, in which the Pareto sets are written, and those of the file.
- Mixed suite: the front and the Pareto set of the mixed problem itself, in 80 problems, with
  the new fields `PB.pf_expression`, `PB.ps_expression`, `PB.reference_point_default`,
  `PB.pareto_note` and `PB.continuous_front`, and `PB.encode`, the inverse of `PB.decode`.
- Ideal and nadir points of ZDT3, Deb513 and MOP6, ideal point of ZDT6, and reference points
  of these three, SSFYY2 and Deb53.
- `HYPERVOLUME.csv` and `HYPERVOLUME_MIXED.csv`: hypervolume of the exact front of 73
  continuous and 67 mixed problems.
- `MIXED_FRONTS.csv`: Pareto sets of 20 mixed problems, arc by arc, saying which ends belong
  to the set.
- `INDEX.txt` of both suites: the mark `[PF known]` in the files whose front is given.
- README: sections on the Pareto fronts and on how to report results.

### Changed (descriptions)
- Mixed suite: `PB.pareto_front_known`, `PB.pareto_set_known`, `PB.pf_type`,
  `PB.ideal_point` and `PB.nadir_point` described the continuous parent problem. **They now
  describe the mixed problem.** Code that read the continuous front from them must use the
  continuous files.
- Mixed suite: for that reason `PB.ideal_point` or `PB.nadir_point` changes, in the eight
  strategies, in CAM1, Deb41, Deb512a, Deb512b, Deb512c, Deb53, DTLZ6, Fonseca and MOP2. In
  DTLZ6n2 the nadir point changes by 5e-11, the correction above.
- The reference in the headers of the continuous files is now this collection.

### Changed (input check)
- Both scaled suites: a NaN in a numeric variable now gives an error. Before, it was accepted
  and a value was returned. The values at all other points are the same.

## [1.2.0] — 2026-12-26

Function values change in 38 problems, those of `CENTRE_SHIFT.csv` and DG02. Results computed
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
  problems (38 in 1.2.0), continuous and mixed, under every strategy, the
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
