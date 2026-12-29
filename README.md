# MOO Benchmark Problems for MATLAB

Benchmark suites of **multiobjective optimization (MOO)** test problems in
MATLAB, for benchmarking derivative-free algorithms under controlled
**scale heterogeneity**, over both **continuous** and **mixed-variable**
decision spaces.

[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![License: CC BY 4.0](https://img.shields.io/badge/Data-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20783713.svg)](https://doi.org/10.5281/zenodo.20783713)

## Overview

This repository provides the base multiobjective problems together with two
parallel collections of self-contained MATLAB test problems, each comprising
**106 problems** instantiated under **8 scaling strategies**:

- **`problems/`** — the 106 base multiobjective problems (AMPL models, converted to
  MATLAB) from which both scaled suites are derived. Included for provenance and
  traceability.
- **`problems_continuous/`** — heterogeneous-scale continuous problems.
  Each variable lives in a continuous interval; scale heterogeneity is
  applied across coordinates.
- **`problems_mixed/`** — heterogeneous mixed-variable problems. A subset
  of coordinates is converted to ordered discrete or categorical variables;
  scale heterogeneity is applied to the continuous block. The 7 problems with
  n = 1 have no discrete or categorical variable, so they stay continuous.

Both scaled collections are derived from the same 106 base multiobjective
functions drawn from the ZDT, DTLZ, WFG, MOP, Lovison, Jin, Deb, and related
families, with dimensions n in {1, 2, 3, 4, 7, 8, 10, 12, 22, 30} and
objective counts m in {2, 3, 4, 5}.

The collection comprises the 100 problems used in the original Direct Multisearch
numerical study (Table 5.1 of Custódio et al., 2011), together with six additional
AMPL models, prepared in 2021 for the development of Discrete Direct Multisearch:
CAM1, CAM2, DTLZ1_4, DTLZ1_5, DTLZ3_4 and DTLZ3_5. CAM1 and CAM2 are described in
Custódio and Madeira (2018).

> **For experiments, use `problems_continuous/` or `problems_mixed/`.** The files
> in `problems/` are the base problems, kept for provenance. They are not shifted,
> so in 31 of them (DTLZ2, for example) the centre of the box is Pareto optimal
> and an algorithm that starts there has a Pareto optimal point at once.

Each generated problem is **self-contained**: it embeds the original problem
code and exposes a uniform runtime interface. The base problems are provided
in `problems/`; the scaling and type-conversion pipeline that produces the
per-strategy instances is not distributed, only its output is.

## Repository structure

```
MOO_Prob_Matlab/
├── README.md
├── LICENSE.md                       # dual license: MIT (.m) + CC-BY 4.0 (other files)
├── CITATION.cff
├── CHANGELOG.md
├── CENTRE_SHIFT.csv                # problems whose optimum was moved off the centre
├── HYPERVOLUME.csv                 # hypervolume of the exact front, 73 continuous problems
├── HYPERVOLUME_MIXED.csv           # the same for 67 mixed problems
├── MIXED_FRONTS.csv                # Pareto sets of 20 mixed problems, arc by arc
├── KNOT_DISTANCES.csv              # distances of the new positions to the usual grids
├── problems/                        # 106 base problems (MATLAB)
│   ├── README.md
│   └── INDEX.txt
├── problems_continuous/
│   ├── README.md
│   ├── INDEX.txt
│   ├── add_strategy.m
│   ├── add_all_strategies.m
│   ├── baseline_1/                  # kappa = 1        (no scaling)
│   ├── moderate_1e4/                # kappa = 1e4
│   ├── progressive_1e6/             # kappa = 1e6      (cyclic geometric)
│   ├── extreme_1e8/                 # kappa = 1e8      (binary partition)
│   ├── spatial_thermal_9e4/         # kappa ≈ 9e4      (multiphysics-inspired)
│   ├── sobol_oscillatory_1e6/       # kappa = 1e6      (continuous QMC)
│   ├── sobol_digit_oscillatory_1e6/ # kappa = 1e6      (binary QMC)
│   └── halton_oscillatory_1e6/      # kappa = 1e6      (alternative QMC)
└── problems_mixed/
    ├── README.md
    ├── INDEX.txt
    ├── add_strategy.m
    ├── add_all_strategies.m
    ├── baseline_1/
    ├── moderate_1e4/
    ├── progressive_1e6/
    ├── extreme_1e8/
    ├── spatial_thermal_9e4/
    ├── sobol_oscillatory_1e6/
    ├── sobol_digit_oscillatory_1e6/
    └── halton_oscillatory_1e6/
```

Each strategy subfolder contains the same 106 problems instantiated at that
strategy's scaling. Continuous problem files are named `<problem>.m`;
mixed-variable problem files are named `<problem>_mix.m`.

## Scaling strategies

| Strategy                      | kappa (upper bound of the contrast) | Description |
| ----------------------------- | ---------------- | ----------------------------- |
| `baseline`                    | 1                | No scaling (original bounds)  |
| `moderate`                    | 1e4              | Moderate uniform contrast     |
| `progressive`                 | 1e6              | Cyclic geometric pattern      |
| `extreme`                     | 1e8              | Binary partition              |
| `spatial_thermal`             | ≈ 9e4            | Multiphysics-inspired         |
| `sobol_oscillatory`           | 1e6              | Continuous quasi-random       |
| `sobol_digit_oscillatory`     | 1e6              | Binary quasi-random           |
| `halton_oscillatory`          | 1e6              | Alternative QMC sequence      |

The contrast reached is the ratio `info.contrast_ratio`. In `spatial_thermal` the scale
factors are 1 and 300, so the ratio is 300 when there are two or more variables to scale,
and kappa = 300^2 = 9e4 is its square. In the other strategies
kappa is only an upper bound of the ratio between the largest and the smallest scale
factor of an instance. Smallest and largest ratio in the instances with at least two
continuous variables to scale:

| Strategy | Continuous suite | Mixed suite (continuous variables only) |
| --- | --- | --- |
| `baseline` | 1 | 1 |
| `moderate` | 4.6 to 1e4 | 4.6 to 1e4 |
| `progressive` | 10 to 1e6 | 10 to 1e6 |
| `extreme` | 1e8 | 1e8 |
| `spatial_thermal` | 300 | 300 |
| `sobol_oscillatory` | 230 to 977 | 230 to 681 |
| `sobol_digit_oscillatory` | 1.08 to 6.7e5 | 1.28 to 1.0e5 |
| `halton_oscillatory` | 2.0e3 to 2.9e4 | 2.0e3 to 1.4e4 |

The ratio is 1 in the eight strategies when there is a single variable to scale: 7
problems of the continuous suite, those with n = 1 (DG01, MHHM1, MLF1, MOP1, SK1,
SSFYY2, Sch1), and 56 of the mixed suite, those with a single continuous
variable.

In the mixed suite, the files of those 56 problems are the same problem in the eight
strategies (only `PB.strategy` and `PB.kappa` differ; the list is in
`problems_mixed/README.md`). The suite therefore has 456 different instances (56 +
50 x 8), not 848. Use each of these 56 problems only once in counts and averages
over strategies. In the recommended set of 103 problems there are 439 different
mixed instances (55 + 48 x 8). In the continuous suite, the 7 problems with n = 1
differ between strategies only in the scale of the single variable, and are
identical in `baseline`, `moderate` and `progressive`: the 103 problems give 810
different continuous instances (96 x 8 + 7 x 6).

> **Note on `sobol_digit_oscillatory`.** In this multiobjective suite the
> digit-oscillatory contrast is **κ = 1e6**, matching the configuration used in
> the DMS-SI-Mix study. The single-objective companion suite
> [`DFO_Benchmark_Suite`](https://github.com/aguilarmadeira/DFO_Benchmark_Suite)
> uses **κ = 1e8** for the same strategy family; the two values are intentional
> and reflect the settings of their respective studies.

## Quick start

The files were tested in MATLAB R2024a and GNU Octave 8.4.

### Continuous problems

```matlab
% Add one continuous strategy to the path
addpath('problems_continuous/extreme_1e8');

% Metadata
info = CAM1();
fprintf('Problem: %s, n=%d, m=%d, strategy=%s, kappa=%.0e\n', ...
        info.problem, info.n, info.m, info.strategy, info.kappa);

% Working bounds and a sample evaluation
[lb, ub] = CAM1('bounds');
x = lb + rand(info.n, 1) .* (ub - lb);
F = CAM1(x);
```

The eight strategy folders have files with the same names, and so does `problems/`.
MATLAB runs the file of the folder added last, so keep only one of them on the path
at a time:

```matlab
rmpath('problems_continuous/extreme_1e8');
addpath('problems_continuous/baseline_1');
which CAM1                      % shows the file in use
```

### Mixed-variable problems

```matlab
% Add one mixed strategy to the path
addpath('problems_mixed/extreme_1e8');

% Metadata and mixed-domain specification
PB = ZDT1_mix();
PD = ZDT1_mix('ProblemData');
vt = ZDT1_mix('var_types');     % per-coordinate type: 'C' / 'D' / 'K'

% Evaluate at a mixed point: xcell is a 1-by-n cell, one entry per variable.
% C: scalar in the interval PD{i}; D: one of the numbers in PD{i}{1}; K: one of the labels in PD{i}.
xcell = PB.x_anchor;            % for example, the centre
F = ZDT1_mix(xcell);
```

Discrete variables take ordered numeric values. Categorical variables are seen by
the algorithm only as labels; their numeric embedding is used internally during
decoding and evaluation. The labels are not in the order of the embedding, so the first and
the last label need not be its smallest and largest values.

### Base problems

```matlab
% Add the base problems to the path
addpath('problems');

F = CAM1([1; 1]);               % objective vector at x
```

These files only evaluate the objectives. The bounds are in the `Bounds:` line of
each header, and n and m in `problems/INDEX.txt`.

## Problem selection for comparative studies

The collection comprises 106 base problems, including all 100 problems used in the
original Direct Multisearch study and six additional instances.

Three problems are retained for reproducibility but are excluded from the recommended set
for aggregate performance comparisons. **MOP6** duplicates the continuous formulation of
**Deb513**, while **L2ZDT6** and **L3ZDT6** have singleton Pareto fronts consisting of the
objective vector (0,1), reached only at x = 0.

The recommended comparison set therefore comprises 103 base problems. The same selection
is applied to the mixed-variable collection to maintain consistency across both suites.
There, L2ZDT6 and L3ZDT6 also have that single point, and MOP6 and Deb513 differ only in
their discrete or categorical values.

## Pareto fronts

The front and the Pareto set are given in the 84 continuous problems where they are
known, in the eight strategies: `info.pareto_front_known`, `info.pf_type`,
`info.pf_expression`, `info.pareto_set_known`, `info.ps_expression`,
`info.ideal_point`, `info.nadir_point`, `info.reference_point_default` and
`info.pareto_note`. In the other 22 they are not given here: Far1, FES1, FES2, FES3,
Kursawe, L2ZDT1 to L2ZDT4, L3ZDT1 to L3ZDT4, lovison4, lovison5, lovison6, MLF2,
MOP3, MOP4, MOP5, QV1 and SK2. Numbers with many digits were computed numerically
and are rounded.

**Coordinates.** The scaling and the shift of the centre do not change the front.
The Pareto set is written in the original coordinates, those of the base problem.
The files give the passage in both directions:

```matlab
info = BK1();                          % continuous: Pareto set x1 = x2 = t, t in [0,5]
x    = info.to_working([2; 2]);        % point of this file
F    = BK1(x);                         % a point of the front
xo   = info.to_original(x);            % [2; 2] again, up to rounding

PB    = IM1_mix();                     % mixed: Pareto set x1 in [1,4], x2 = 2
xcell = PB.encode([3; 2]);             % original coordinates -> cell array
F     = PB.func_F(xcell);
xo    = PB.decode(xcell);
```

**Mixed suite.** Since 1.3.0 the fields of `PB` with these names describe the mixed
problem itself, and not the continuous one. The front is given in 80 of the 84
problems. `PB.continuous_front` says how much of the continuous front the mixed
problem has: `'whole'` (33 problems), `'part'` (30), `'none'` (21) or `'not
determined'` (22). See `problems_mixed/README.md`. Where the Pareto set has many
arcs, they are in `MIXED_FRONTS.csv`.

## Reporting results

- State the version, the suite and the strategies used, and which problems were left out.
- Report the problems whose optimum is at a limit of the box separately (list below).
- Mixed suite: count each of the 56 problems with a single continuous variable only once.
- Use the front of the problem solved: `info` for the continuous one, `PB` for the mixed one.
- Where the front is not given, build one reference set per problem from the nondominated
  points of all the methods compared, and say so. Indicators computed in this way are
  relative to those methods, and are not comparable with those of other studies.
- Choose the set by the question. Of the 103 recommended problems, 96 have a discrete or
  categorical variable in the mixed suite, and 48 have two or more continuous variables
  there: only these 48 change with the strategy in the mixed suite.
- The hypervolume of the front is given in 72 of the 103 problems in the continuous suite
  and in 66 in the mixed suite, 60 of them among the 96. With four or five objectives it is
  given only in DTLZ problems. When two suites are compared, use the problems in both sets.
- In OKA1 and OKA2 the objectives have cube roots that vanish on the front. Double precision
  leaves up to about 3e-5 there, so do not compare with the exact front with a smaller
  tolerance.
- Average first over the strategies of each problem, then over the problems.
- State how the objectives were normalised and the reference point of the hypervolume.
  In IKK1, L2ZDT6 and L3ZDT6 the ideal and nadir points have equal components, so do not
  divide by their difference there.
- The continuous files project a point outside the bounds onto the box, without a warning.
  Check the bounds in the solver. A NaN gives an error. The mixed files stop with an error
  if a value is not admissible, NaN and Inf included.

## Centre of the box

Since 1.1.0 the centre of the box is not Pareto optimal in any instance of the
scaled suites, so starting from it does not supply a Pareto optimal point. The base
problems in `problems/` keep their original position, so use the scaled suites
(also for kappa = 1, in `baseline_1/`) to compare algorithms.

## Position of the optimum

Up to 1.1.1 the shifted optima were at multiples of 1/64 of the box, which could
favour solvers that sample dyadic grids. Since 1.2.0 the 156 positions of the 37
shifted problems follow a fixed deterministic rule that uses no information about
any solver. They were checked to satisfy the following:

- all are in [0.2, 0.8] of the box, and none is closer than 0.005 to the centre or
  to a fraction with denominator up to 6;
- none is a point of the grids below, and the mean distance to the nearest grid
  point is close to that of uniform random points (0.250 cells).

| Grid | 1/64 | 1/128 | 1/256 | 1/1024 | 1/100 | 1/81 | 1/243 |
|---|---|---|---|---|---|---|---|
| Mean distance (cells) | 0.247 | 0.244 | 0.247 | 0.255 | 0.248 | 0.236 | 0.264 |

See `CENTRE_SHIFT.csv` (positions) and `KNOT_DISTANCES.csv` (distance of each one).
Other positions of the same problems are kept as a reserved test set, not published.

**Optima at a limit of the box, continuous suite.** In these problems some variables have
their optimum always at a limit, and a shift that keeps the box cannot move it. Solvers
that sample the limits reach it directly, so report these problems separately. These
are the cases known in the continuous suite; the front of 22 problems is not given
here, and there may be others. Being at that limit is necessary, not sufficient, for a
point to be optimal. The names of the variables and the limits (lower or upper) are the
same in the original and in the working coordinates:

- ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6, DTLZ6n2, Deb513, MOP6, Deb521a,
  Deb521b, IM1, Jin2, Jin3, Jin4, lovison2 (x1, at one limit or the other), VU2 (x2),
  CL1 (x3);
- ex005: at every optimum x1 is at its lower limit or x2 at its upper limit, but
  neither of them always;
- L2ZDT6 and L3ZDT6: all the variables are at their lower limit (see above);
- L2ZDT2 and L3ZDT2: x3, x4, x6, x12, x13, x19, x21 and x29 are at their lower limit
  (found by numerical search, not proved).

**Optima at a fixed decimal fraction, continuous suite,** kept as in the literature (cases
known, as a fraction of the original interval of the variable): 0.35 (WFG1 to WFG7, I1 and I4 in x5
to x8; WFG9 and I2 in x8), 0.2 (Deb512a, Deb512b, Deb512c, Deb53) and 0.6 (CAM1) in x2.
Three more are close to such a fraction, not at it: approximately 0.2000118 (Deb41, x2),
0.8999972 (CAM2, x2) and 0.1000012 (TKLY1, x2 to x4, which also has a local optimum near 0.9).
WFG3 also has Pareto optimal points where the distance variables are not at 0.35.

**These two lists do not apply to the mixed suite,** where the discrete and
categorical values can move the optimum. In WFG5_mix, for example, x5, x6 and x8 are
optimal at the limits of their intervals, and not at 0.35. Use `PB.ps_expression`
there.

## Hypervolume

`HYPERVOLUME.csv` gives the hypervolume of the exact Pareto front of 73 problems of
the continuous suite, for the default reference point
(`info.reference_point_default`) and without normalisation. It is the same in the
eight strategies. In 31 of them the reference point and the value are those of 1.1.x
and 1.2.0. In the other 42 the reference point is ideal + 1.1*(nadir - ideal).

`HYPERVOLUME_MIXED.csv` gives the same for 67 mixed problems. The reference point is
that of the continuous problem if the whole mixed front is strictly inside it, and
otherwise ideal + 1.1*(nadir - ideal) of the mixed front
(`PB.reference_point_default`). The two files must not be exchanged, except in the
problems with `yes` in the last column.

Use these values, and not the hypervolume of a finite sample of the front, as the
denominator of a hypervolume ratio: a sample underestimates it, mostly with four and
five objectives, and the ratio can then exceed 1. In the problems with a known front
that are not in the files, the hypervolume is not given.

## Citation

If you use these benchmark suites, please cite:

```bibtex
@software{Madeira_MOO_Prob_Matlab_2026,
  author    = {Madeira, J. F. A.},
  title     = {{MOO\_Prob\_Matlab}: Continuous and mixed-variable {MATLAB}
               benchmark suites for multiobjective optimization},
  year      = {2026},
  version   = {1.3.0},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.20783713},
  url       = {https://doi.org/10.5281/zenodo.20783713}
}
```

### Related publications

- **DMS-SI-Mix**: Madeira, J.F.A. (2026). *A Scale-Invariant Direct
  Multisearch Method for Mixed-Variable Multiobjective Optimization.*
  (under review).
- **DMS (original)**: Custódio, A.L., Madeira, J.F.A., Vaz, A.I.F.,
  Vicente, L.N. (2011). *Direct Multisearch for Multiobjective
  Optimization.* SIAM J. Optim. 21(3), 1109–1140.
  [DOI:10.1137/10079731X](https://doi.org/10.1137/10079731X)
- **MultiGLODS** (CAM1 and CAM2): Custódio, A.L., Madeira, J.F.A. (2018). *MultiGLODS:
  global and local multiobjective optimization using direct search.* J. Global Optim.
  72(2), 323–345.
  [DOI:10.1007/s10898-018-0618-1](https://doi.org/10.1007/s10898-018-0618-1)

## License

Dual license:

| Component     | License                                                   | Files       |
| ------------- | --------------------------------------------------------- | ----------- |
| Source code   | [MIT](https://opensource.org/licenses/MIT)                | `.m` files  |
| Documentation and data | [CC-BY 4.0](https://creativecommons.org/licenses/by/4.0/) | `.md`, `.csv`, `.txt` and `.cff` files |

See [LICENSE.md](LICENSE.md).

## Acknowledgments

This work was supported by Fundação para a Ciência e a Tecnologia (FCT)
through LAETA (project UID/50022/2025).

The files of `problems/` are MATLAB conversions of AMPL models: 100 used in the
DMS study and six prepared in 2021 (see Overview).

## Contact

**J. F. A. Madeira**
IDMEC, Instituto Superior Técnico, Universidade de Lisboa
ISEL, Instituto Politécnico de Lisboa
Email: aguilarmadeira@tecnico.ulisboa.pt
ORCID: [0000-0001-9523-3808](https://orcid.org/0000-0001-9523-3808)
