# fvtrans — finite-volume tracer transport on a Gaussian grid

`fvtrans` is a small Fortran 2008 library for conservative, positivity-preserving transport of tracers on a global
Gaussian latitude–longitude grid. It implements the flux-form semi-Lagrangian (FFSL) scheme of Lin and Rood (1996),
in the form of Putman and Lin (2007, eqs. 16–18), with PPM or van Leer reconstructions. It was written for the
water vapour and water isotopologues of the ECBilt atmosphere in iLOVECLIM, and is independent of that model.

## Scope

- Global grid on Gaussian latitudes (any even number of latitudes); each latitude row is a full periodic ring; the
  poles are faces with zero flux.
- Two-dimensional: one layer per call (multi-level hosts loop over levels; no vertical transport).
- Serial (whole rows are needed for the zonal integer shifts and the cross-polar reconstruction).
- Face fluxes are given by the caller for the whole step; for spectral models, `fvt_specflux_mod` computes them from
  the spectral stream function and velocity potential.

## Modules

| Module             | Content                                                                                       |
| ------------------ | --------------------------------------------------------------------------------------------- |
| `fvt_kinds_mod`    | kinds and constants (`fvt_ip`, `fvt_dp`, `fvt_pi`); the only dependency of the other modules  |
| `fvt_legendre_mod` | Gaussian nodes and weights, normalised associated Legendre functions, any triangular truncation |
| `fvt_grid_mod`     | FV cells on the Gaussian grid: faces from the cumulative Gaussian weights, areas `w_j Δλ`     |
| `fvt_ffsl_mod`     | the FFSL step: density mode and ratio mode (carrier plus ratios), limiters, positivity        |
| `fvt_specflux_mod` | face fluxes from spectral ψ and χ (rotational part discretely non-divergent)                  |

Each module documents its contract in its header. Fields are `(nlat, nlon)`, row 1 southernmost. Face fluxes are
in units of the cell areas on the unit sphere (the face integral of `u·n dl dt / a²`), so that a flux divided by
the upwind cell area is a Courant number.

`fvt_specflux_mod` takes spectral coefficients in the convention of ECBilt (triangular truncation, index ordered
`m` outer and `n` inner, no Condon–Shortley phase, NAG FFT normalisation); a host with another convention needs an
adapter or a rescaling.

## Building

No preprocessor, include file or external library is needed. Compile in dependency order:

```
fvt_kinds_mod.f90  fvt_legendre_mod.f90  fvt_grid_mod.f90  fvt_ffsl_mod.f90  fvt_specflux_mod.f90
```

The kinds are 4-byte integers and IEEE double precision, so arrays of a host's double precision are passed
directly. The sources sit at the top level of the repository, so a host can mount it as a submodule and compile
that directory (`tests/` is not part of the library).

## Tests

In `tests/` (gfortran; the evaluation suite also needs netCDF-Fortran and, for the figures, Python 3 with numpy,
matplotlib and netCDF4):

```
make -C tests check                 # pass/fail tests of the grid, the FFSL core and the face fluxes
make -C tests check COEF=<coef.dat> # also checks the Legendre tables against ECBilt's coef.dat
tests/run_suite.sh <outdir> [--full] # evaluation suite and figures (Williamson et al. 1992, case 1;
                                     # Lauritzen et al. 2012 test cases), T21 to T85 (T170 with --full)
```

A host model can add its own transport schemes to the evaluation suite through the optional arguments of
`fvt_suite_run` (`tests/fvt_suite_mod.f90`); iLOVECLIM does so to compare with the current ECBilt spectral scheme.

## References

- Lin, S.-J. and Rood, R. B. (1996), Mon. Weather Rev., 124, 2046–2070.
- Putman, W. M. and Lin, S.-J. (2007), J. Comput. Phys., 227, 55–78.
- Colella, P. and Woodward, P. R. (1984), J. Comput. Phys., 54, 174–201.
- Williamson, D. L. et al. (1992), J. Comput. Phys., 102, 211–224.
- Lauritzen, P. H. et al. (2012), Geosci. Model Dev., 5, 887–901.

## Citation

Citation metadata are in `CITATION.cff` (GitHub: "Cite this repository"). Released versions are archived on Zenodo
with a DOI.

## History and licence

Developed in iLOVECLIM (ROADMAP steps 1 and 2 of the water isotope work, commit labels `wiso:<step>:<nnnn>`) and
extracted with its history in November 2026; the version numbers in the commit messages are those of iLOVECLIM.

Copyright 2026 Didier M. Roche (a.k.a. dmr) | iLOVECLIM / FRATRES coding group. Licensed under the Apache License,
Version 2.0 (see `LICENSE`).
