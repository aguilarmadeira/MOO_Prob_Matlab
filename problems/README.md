# Base problems

> **For experiments, use `problems_continuous/` or `problems_mixed/`.** The files
> in this folder are the base problems, kept for provenance. They are not shifted,
> so in 31 of them (DTLZ2, for example) the centre of the box is Pareto optimal
> and an algorithm that starts there has a Pareto optimal point at once.

The 106 base multiobjective test problems, in MATLAB, from which both
`problems_continuous/` and `problems_mixed/` are derived.

The collection comprises the 100 problems used in the original **Direct Multisearch
(DMS)** numerical study, together with six additional models, prepared in 2021 for the
development of Discrete Direct Multisearch: CAM1, CAM2, DTLZ1_4, DTLZ1_5, DTLZ3_4 and
DTLZ3_5. The files here are MATLAB conversions of the **AMPL** models, with the
differences listed below, and are included
for provenance and traceability: every scaled instance under
`problems_continuous/<strategy>/` and `problems_mixed/<strategy>/` is obtained
by applying a scaling strategy (and, for the mixed suite, a type conversion)
to the corresponding base problem here. In particular, the `baseline_1/`
folders reproduce these base problems at contrast kappa = 1 (original bounds,
no scale heterogeneity), except in the 37 problems of `CENTRE_SHIFT.csv`, where
the scaled suites also move the optimum away from the centre of the box. The base
problems are not shifted: in 31 of these 37 the centre is Pareto optimal here.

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

## Differences from the AMPL models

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

The other functions follow the AMPL models, which are not always the formulas of the
paper cited in the header:

- **CAM1, CAM2**: adapted from Section 4.1 of Deb (1999), as in Custódio and Madeira
  (2018). The amplitude of the second Gaussian is 1.9 in CAM1 (0.8 in Deb's problem, which
  is Deb41), and CAM2 has a third Gaussian, of amplitude 1.2.
- **L1ZDT4, L2ZDT1 to L2ZDT4, L2ZDT6, L3ZDT1 to L3ZDT4, L3ZDT6**: the files return the two
  objectives without any normalisation.

## Provenance and attribution

- 100 problems of the DMS study (Table 5.1 of the paper) and six models of 2021. The
  origin of each one is in the header of its file.
- Each family carries its own original attribution (Zitzler-Deb-Thiele,
  Deb-Thiele-Laumanns-Zitzler, Huband et al., Lovison, Jin et al., and others).
- If you use these problems, please cite the DMS paper (see the repository
  `README.md` and `CITATION.cff`), and the originating family references where
  appropriate.
