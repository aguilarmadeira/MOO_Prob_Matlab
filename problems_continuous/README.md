# continuous benchmark suite

Heterogeneous-scale **continuous** multiobjective optimization problems:
106 problems, each instantiated under 8 scaling strategies.

Each strategy subfolder contains 106 self-contained `<problem>.m` files.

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

In `spatial_thermal` the scale factors are 1 and 300 and kappa = 300^2 = 9e4. The ratio
between them (`info.contrast_ratio`) is 300 when there are two or more variables. In the other strategies
kappa is only an upper bound of the ratio; the table of the repository README gives
the ratios reached. With a single variable (7 problems) the ratio is always 1.

## Usage

Add one strategy with `add_strategy('extreme')`. The eight folders have files with
the same names, so MATLAB runs those of the folder added last. To change strategy,
call `add_strategy` again. After `add_all_strategies` only the last folder
(`halton_oscillatory_1e6/`) is visible. See `INDEX.txt` for the full problem list.

## Pareto metadata

`info.ps_expression` is given in the **original** coordinates `x_orig`.
`info.mapping` gives the map from working coordinates `x` to `x_orig`. In the
37 problems of `CENTRE_SHIFT.csv` it includes the centre shift
(`info.centre_knots`), also in `baseline_1/`.

DTLZ5 and DTLZ6 follow the numbering of the CEC 2002 paper. They are DTLZ6 and
DTLZ7, respectively, in Deb et al. (2001, 2005) and in most current libraries.

See the [repository README](../README.md) for the full description,
citation, and license.
