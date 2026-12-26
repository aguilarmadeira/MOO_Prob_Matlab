# Base problems (original DMS formulations)

> **For experiments, use `problems_continuous/` or `problems_mixed/`.** The files
> in this folder are the base problems, kept for provenance. They are not shifted,
> so in 32 of them (DTLZ2, for example) the centre of the box is Pareto optimal
> and an algorithm that starts there has an advantage.

The 108 base multiobjective test problems, in MATLAB, from which both
`problems_continuous/` and `problems_mixed/` are derived.

These are the multiobjective benchmark collection assembled for the
**Direct Multisearch (DMS)** study, where they are distributed as **AMPL**
formulations. The files here are MATLAB conversions of those original
formulations, verified against the original specifications, and are included
for provenance and traceability: every scaled instance under
`problems_continuous/<strategy>/` and `problems_mixed/<strategy>/` is obtained
by applying a scaling strategy (and, for the mixed suite, a type conversion)
to the corresponding base problem here. In particular, the `baseline_1/`
folders reproduce these base problems at contrast kappa = 1 (original bounds,
no scale heterogeneity), except in the 38 problems of `CENTRE_SHIFT.csv`, where
the scaled suites also move the optimum away from the centre of the box. The base
problems are not shifted: in 32 of these 38 the centre is Pareto optimal here.

## Interface

Each base problem is a self-contained MATLAB file `<problem>.m` that evaluates the
objectives:

```matlab
F = <problem>(x);         % objective vector at x
```

The bounds are in the `Bounds:` line of the header of each file, and n and m in
`INDEX.txt`. The scaled files also give them (`info.lb_orig`, `info.ub_orig`).

Problems span the ZDT, DTLZ, WFG, MOP, Lovison, Jin, Deb, and related
families, with n in {1, 2, 3, 4, 7, 8, 10, 12, 22, 30} and m in {2, 3, 4, 5}.

## Differences from the DMS formulations

- **DTLZ4, DTLZ4n2**: the DMS formulation also applies the power alpha = 100 in the
  distance function g. Since 1.1.0 it applies to the position variables only, as
  in Deb et al. (2002).
- **WFG1**: `b_flat` is evaluated by intervals and limited to [0,1], as in the WFG
  toolkit. The formula is the same, but the single expression of the DMS
  formulation rounds to a negative number at the optimum, and the following power
  of 0.02 then gives complex values. Since 1.1.1, a distance variable within
  4 eps of its optimum (0.35 of the interval) is taken to be at the optimum:
  without this, rounding errors of 1e-16 become 0.48 after the power of 0.02 and
  the exact front cannot be reached.

## Provenance and attribution

- Collection assembled for the DMS study; the original AMPL formulations are
  available at the FCT NOVA Problems Collections page.
- Each family carries its own original attribution (Zitzler-Deb-Thiele,
  Deb-Thiele-Laumanns-Zitzler, Huband et al., Lovison, Jin et al., and others).
- If you use these problems, please cite the DMS paper (see the repository
  `README.md` and `CITATION.cff`), and the originating family references where
  appropriate.
