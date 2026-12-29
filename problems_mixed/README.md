# mixed-variable benchmark suite

Heterogeneous-scale **mixed-variable** multiobjective optimization problems:
106 problems, each instantiated under 8 scaling strategies.

Each strategy subfolder contains 106 self-contained `<problem>_mix.m` files.

## Strategies

| Folder                          | kappa (upper bound of the contrast) |
| ------------------------------- | ---------------- |
| `baseline_1/`                   | 1                |
| `moderate_1e4/`                 | 1e4              |
| `progressive_1e6/`              | 1e6              |
| `extreme_1e8/`                  | 1e8              |
| `spatial_thermal_9e4/`          | ≈ 9e4            |
| `sobol_oscillatory_1e6/`        | 1e6              |
| `sobol_digit_oscillatory_1e6/`  | 1e6              |
| `halton_oscillatory_1e6/`       | 1e6              |

In `spatial_thermal` the scale factors are 1 and 300 and kappa = 300^2 = 9e4. The ratio
between them is 300 when there are two or more continuous variables. In the other strategies
kappa is only an upper bound of the ratio; the table of the repository README gives
the ratios reached. In 56 problems only one variable is continuous, so the ratio is 1
in the eight strategies.

The files of those 56 problems are the same problem in the eight strategies: only
`PB.strategy` and `PB.kappa` differ. The suite therefore has 456 different instances
(56 + 50 x 8), not 848. Use each of these problems only once in counts and averages
over strategies: BK1, CAM1, CAM2, Deb41, Deb512a, Deb512b, Deb512c, Deb513, Deb521a,
Deb521b, Deb53, DG01, DTLZ1n2, DTLZ2n2, DTLZ3n2, DTLZ4n2, DTLZ5n2, DTLZ6n2, ex005,
Far1, Fonseca, IKK1, IM1, Jin1, Jin2, Jin3, Jin4, Kursawe, LE1, lovison1, lovison2,
lovison3, lovison4, lovison5, lovison6, LRS1, MHHM1, MHHM2, MLF1, MLF2, MOP1, MOP3,
MOP4, MOP5, MOP6, MOP7, OKA1, OKA2, Sch1, SK1, SP1, SSFYY1, SSFYY2, VFM1, VU1, VU2.

The 7 problems with n = 1 (DG01, MHHM1, MLF1, MOP1, SK1, SSFYY2, Sch1) have no
discrete or categorical variable: they are continuous problems with the interface of
this suite.

## Usage

Add one strategy with `add_strategy('extreme')`. The eight folders have files with
the same names, so MATLAB runs those of the folder added last. To change strategy,
call `add_strategy` again. After `add_all_strategies` only the last folder
(`halton_oscillatory_1e6/`) is visible. See `INDEX.txt` for the full problem list.

## Pareto metadata

Since 1.3.0 `PB.pareto_front_known`, `PB.pf_type`, `PB.pf_expression`,
`PB.pareto_set_known`, `PB.ps_expression`, `PB.ideal_point`, `PB.nadir_point`,
`PB.reference_point_default` and `PB.pareto_note` describe the **mixed problem
itself**. Up to 1.2.0 those that existed described the continuous parent problem.
The discrete and categorical values can leave out part of the continuous front, or
all of it, and `PB.continuous_front` says which case it is:

- `'whole'`, the two fronts are the same (33 problems): Deb513, Deb521a, Deb521b,
  DG01, DTLZ1n2, DTLZ2n2, DTLZ3n2, DTLZ4n2, DTLZ5, DTLZ5n2, DTLZ6n2, IKK1, IM1,
  Jin2, Jin3, Jin4, L1ZDT4, L2ZDT6, L3ZDT6, LRS1, MHHM1, MLF1, MOP1, MOP6, Sch1,
  SK1, SSFYY2, VU2, ZDT1, ZDT2, ZDT3, ZDT4, ZDT6.
- `'part'`, some points of the continuous front are reached, and the front of the
  mixed problem has others or only those (30 problems): BK1, CL1, DPAM1, DTLZ1,
  DTLZ1_4, DTLZ1_5, DTLZ2, DTLZ3, DTLZ3_4, DTLZ3_5, DTLZ4, DTLZ6, ex005, Fonseca,
  Jin1, LE1, lovison1, lovison2, lovison3, MHHM2, MOP2, MOP7, OKA1, OKA2, SP1,
  SSFYY1, VFM1, VU1, WFG3, ZLT1.
- `'none'`, no point of the continuous front is reached, and the front of the mixed
  problem is another one (21 problems): CAM1, CAM2, Deb41, Deb512a, Deb512b,
  Deb512c, Deb53, I1, I2, I3, I4, I5, TKLY1, WFG1, WFG2, WFG4, WFG5, WFG6, WFG7,
  WFG8, WFG9. In I3, I5, WFG8 and WFG9 the front of the mixed problem is not given.
- `'not determined'` (22 problems): those whose continuous front is not given here
  either.

The front is therefore given in 80 mixed problems, and is the same in the eight
strategies. In the 26 others, use a reference front computed for the mixed problem,
not the continuous one. In DTLZ4 the front of the mixed problem has about 84 % of
the hypervolume of the continuous front.

**Coordinates.** `PB.ps_expression` is in the original coordinates. `PB.encode(xo)`
gives the cell array of a point in these coordinates, and stops with an error if a
discrete or categorical value is not one of those of the file. `PB.decode(xcell)` is
the inverse.

**`MIXED_FRONTS.csv`** (in the main folder) has the Pareto sets made of several arcs
or points, one per row: the values of the discrete and categorical variables, the
variable that moves and its limits, all in the original coordinates. `from_included`
and `to_included` are 1 if that end belongs to the set, and 0 if not. A row with
`from` = `to` is a single point. An arc can be very narrow: in one of OKA2, x1 moves
7.6e-12 and f2 changes by 3.3e-4. Problems: BK1, CL1, DPAM1, DTLZ6, ex005, Fonseca,
Jin1, LE1, lovison1, lovison2, lovison3, MHHM2, MOP2, MOP7, OKA1, OKA2, SP1, SSFYY1,
VFM1, VU1.

**`HYPERVOLUME_MIXED.csv`** has the hypervolume of 67 of the 80 fronts, for
`PB.reference_point_default`.

## Centre shift

In the 37 problems of `CENTRE_SHIFT.csv`, `PB.Dj_vals` are the values shown to
the algorithm and `PB.Dj_orig` the original ones (only when the variable j is shifted: DTLZ1_4,
DTLZ1_5, DTLZ3_4 and DTLZ3_5 have no `PB.D3_orig`, because x3 is not). `PB.x_anchor` is the centre: the
midpoint for C, the nearest grid value for D, and for K the level whose hidden
position is nearest to the midpoint. It is not Pareto optimal in any problem.

See the [repository README](../README.md) for the full description,
citation, and license.
