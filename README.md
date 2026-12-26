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
**108 problems** instantiated under **8 scaling strategies**:

- **`problems/`** — the 108 base multiobjective problems (original Direct
  Multisearch formulations, converted to MATLAB) from which both scaled suites
  are derived. Included for provenance and traceability.
- **`problems_continuous/`** — heterogeneous-scale continuous problems.
  Each variable lives in a continuous interval; scale heterogeneity is
  applied across coordinates.
- **`problems_mixed/`** — heterogeneous mixed-variable problems. A subset
  of coordinates is converted to ordered discrete or categorical variables;
  scale heterogeneity is applied to the continuous block.

Both scaled collections are derived from the same 108 base multiobjective
functions drawn from the ZDT, DTLZ, WFG, MOP, Lovison, Jin, Deb, and related
families, with dimensions n in {1, 2, 3, 4, 7, 8, 10, 12, 22, 30} and
objective counts m in {2, 3, 4, 5}.

> **For experiments, use `problems_continuous/` or `problems_mixed/`.** The files
> in `problems/` are the base problems, kept for provenance. They are not shifted,
> so in 32 of them (DTLZ2, for example) the centre of the box is Pareto optimal
> and an algorithm that starts there has an advantage.

Each generated problem is **self-contained**: it embeds the original problem
code and exposes a uniform runtime interface. The base problems are provided
in `problems/`; the scaling and type-conversion pipeline that produces the
per-strategy instances is not distributed, only its output is.

## Repository structure

```
MOO_Prob_Matlab/
├── README.md
├── LICENSE.md                       # dual license: MIT (.m) + CC-BY 4.0 (.md)
├── CITATION.cff
├── CHANGELOG.md
├── CENTRE_SHIFT.csv                # problems whose optimum was moved off the centre
├── KNOT_DISTANCES.csv              # distances of the new positions to the usual grids
├── problems/                        # 108 base problems (original DMS, MATLAB)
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

Each strategy subfolder contains the same 108 problems instantiated at that
strategy's scaling. Continuous problem files are named `<problem>.m`;
mixed-variable problem files are named `<problem>_mix.m`.

## Scaling strategies

| Strategy                      | Contrast (kappa) | Description                   |
| ----------------------------- | ---------------- | ----------------------------- |
| `baseline`                    | 1                | No scaling (original bounds)  |
| `moderate`                    | 1e4              | Moderate uniform contrast     |
| `progressive`                 | 1e6              | Cyclic geometric pattern      |
| `extreme`                     | 1e8              | Binary partition (worst-case) |
| `spatial_thermal`             | ≈ 9e4            | Multiphysics-inspired         |
| `sobol_oscillatory`           | 1e6              | Continuous quasi-random       |
| `sobol_digit_oscillatory`     | 1e6              | Binary quasi-random           |
| `halton_oscillatory`          | 1e6              | Alternative QMC sequence      |

In `spatial_thermal` the scale factors are 1 and 300, so the ratio between them
(`info.contrast_ratio`) is 300 and kappa = 300^2 = 9e4. In the other strategies
kappa bounds the ratio itself; the ratio of an instance can be smaller, mostly
when it has few variables.

> **Note on `sobol_digit_oscillatory`.** In this multiobjective suite the
> digit-oscillatory contrast is **κ = 1e6**, matching the configuration used in
> the DMS-SI-Mix study. The single-objective companion suite
> [`DFO_Benchmark_Suite`](https://github.com/aguilarmadeira/DFO_Benchmark_Suite)
> uses **κ = 1e8** for the same strategy family; the two values are intentional
> and reflect the settings of their respective studies.

## Quick start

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
decoding and evaluation.

### Base problems

```matlab
% Add the base problems to the path
addpath('problems');

F = CAM1([1; 1]);               % objective vector at x
```

These files only evaluate the objectives. The bounds are in the `Bounds:` line of
each header, and n and m in `problems/INDEX.txt`.

## Repeated problems

Two pairs of the 108 problems are the same function on the same box, as in the
original DMS collection: **CAM1 = Deb213** and **MOP6 = Deb513**. Keep only one of
each pair in averages or performance profiles. In the mixed suite the two problems
of a pair have different discrete or categorical values.

## Centre of the box

Since 1.1.0 the centre of the box is not Pareto optimal in any instance of the
scaled suites, so an algorithm that starts from it has no advantage. The base
problems in `problems/` keep their original position, so use the scaled suites
(also for kappa = 1, in `baseline_1/`) to compare algorithms.

## Position of the optimum

Up to 1.1.1 the shifted optima were at multiples of 1/64 of the box, which could
favour solvers that sample dyadic grids. Since 1.2.0 the 157 positions of the 38
shifted problems follow a fixed deterministic rule that uses no information about
any solver. They were checked to satisfy the following:

- all are in [0.2, 0.8] of the box, and none is closer than 0.005 to the centre or
  to a fraction with denominator up to 6;
- none is a point of the grids below, and the mean distance to the nearest grid
  point is close to that of uniform random points (0.250 cells).

| Grid | 1/64 | 1/128 | 1/256 | 1/1024 | 1/100 | 1/81 | 1/243 |
|---|---|---|---|---|---|---|---|
| Mean distance (cells) | 0.248 | 0.243 | 0.246 | 0.257 | 0.249 | 0.236 | 0.263 |

See `CENTRE_SHIFT.csv` (positions) and `KNOT_DISTANCES.csv` (distance of each one).
Other positions of the same problems are kept as a reserved test set, not published.

**Optima at a limit of the box.** In these problems some variables have their
optimum always at a limit, and a shift that keeps the box cannot move it. Solvers
that sample the limits reach it directly, so report these problems separately:

- ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6, DTLZ6n2, Deb513, MOP6, Deb521a,
  Deb521b, IM1, Jin2, Jin3, Jin4, lovison2, VU2 (x2), ex005 (x2), CL1 (x3);
- in part of the variables only: L2ZDT1, L2ZDT2, L2ZDT3, L2ZDT6, L3ZDT1, L3ZDT2,
  L3ZDT3, L3ZDT6.

**Optima at a fixed decimal fraction,** kept as in the literature: 0.35 (WFG1 to
WFG7, WFG9 in x8, I1, I4), 0.2 (Deb512a, Deb512b, Deb512c, Deb53), 0.6 (CAM1,
Deb213) and 0.9 (TKLY1).

## Citation

If you use these benchmark suites, please cite:

```bibtex
@software{Madeira_MOO_Prob_Matlab_2026,
  author    = {Madeira, J. F. A.},
  title     = {{MOO\_Prob\_Matlab}: Continuous and mixed-variable {MATLAB}
               benchmark suites for multiobjective optimization},
  year      = {2026},
  version   = {1.2.0},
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

## License

Dual license:

| Component     | License                                                   | Files       |
| ------------- | --------------------------------------------------------- | ----------- |
| Source code   | [MIT](https://opensource.org/licenses/MIT)                | `.m` files  |
| Documentation | [CC-BY 4.0](https://creativecommons.org/licenses/by/4.0/) | `.md` files |

See [LICENSE.md](LICENSE.md).

## Acknowledgments

This work was supported by Fundação para a Ciência e a Tecnologia (FCT)
through LAETA (project UID/50022/2025).

The original AMPL formulations were developed for the DMS study and are
available at the FCT NOVA Problems Collections page; their verified MATLAB
conversions are provided in `problems/`.

## Contact

**J. F. A. Madeira**
IDMEC, Instituto Superior Técnico, Universidade de Lisboa
ISEL, Instituto Politécnico de Lisboa
Email: aguilarmadeira@tecnico.ulisboa.pt
ORCID: [0000-0001-9523-3808](https://orcid.org/0000-0001-9523-3808)
