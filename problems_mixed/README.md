# mixed-variable benchmark suite

Heterogeneous-scale **mixed-variable** multiobjective optimization problems:
108 problems, each instantiated under 8 scaling strategies.

Each strategy subfolder contains 108 self-contained `<problem>_mix.m` files.

## Strategies

| Folder                          | Contrast (kappa) |
| ------------------------------- | ---------------- |
| `baseline_1/`                   | 1                |
| `moderate_1e4/`                 | 1e4              |
| `progressive_1e6/`              | 1e6              |
| `extreme_1e8/`                  | 1e8              |
| `spatial_thermal_9e4/`          | ≈ 9e4            |
| `sobol_oscillatory_1e6/`        | 1e6              |
| `sobol_digit_oscillatory_1e6/`  | 1e6              |
| `halton_oscillatory_1e6/`       | 1e6              |

In `spatial_thermal` the scale factors are 1 and 300, so the ratio between them
(over the continuous variables) is 300 and kappa = 300^2 = 9e4. In the other strategies
kappa bounds the ratio itself; the ratio of an instance can be smaller, mostly
when it has few variables.

## Usage

Add one strategy with `add_strategy('extreme')`. The eight folders have files with
the same names, so MATLAB runs those of the folder added last. To change strategy,
call `add_strategy` again. After `add_all_strategies` only the last folder
(`halton_oscillatory_1e6/`) is visible. See `INDEX.txt` for the full problem list.

## Pareto metadata

`PB.pf_type`, `PB.ideal_point`, `PB.nadir_point` and the `*_known` flags
describe the **continuous parent problem**. The discrete and categorical grids
do not always contain the continuous optimum. In particular, no point of
CAM1, Deb213, Deb41, Deb512a, Deb512b, Deb512c, Deb53 or WFG1 to WFG9 in mixed
form lies on the continuous front, so use a reference front computed for the
mixed instance for these 16 problems.

## Centre shift

In the 33 problems of `CENTRE_SHIFT.csv`, `PB.Dj_vals` are the values shown to
the algorithm and `PB.Dj_orig` the original ones. `PB.x_anchor` is the centre: the
midpoint for C, the nearest grid value for D, and for K the level whose hidden
position is nearest to the midpoint. It is not Pareto optimal in any problem.

See the [repository README](../README.md) for the full description,
citation, and license.
