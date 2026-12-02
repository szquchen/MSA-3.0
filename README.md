# MSA-3.0

This repository contains Python scripts to perform various manipulations
of permutationally invariant polynomials similar to those in
PaulLHouston/PESPIP, including basis purification, pruning, attaching
reverse-mode derivatives, etc.

For those tasks, PaulLHouston/PESPIP used Mathematica, which is not
freely available for everyone. This project provides equivalent programs
in Python.

Run `python3 msa_driver.py` to read `msa.inp`, generate the EMSA basis, and
optionally build and run a potential fit. See [the driver instructions](docs/msa_driver.md).

`postemsa.py` generates Fortran basis evaluations and reverse-mode Cartesian
energy gradients from MONO/POLY tables. See [the gradient usage and validation
notes](docs/derivatives_summary.md) for the calling sequence and tests.
