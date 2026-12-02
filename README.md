# MSA-3.0

This repository is an improved version of
[szquchen/MSA-2.0](https://github.com/szquchen/MSA-2.0) that generates
permutationally invariant polynomials (PIPs) and fits potential energy
surfaces (PESs) of molecules.

This package consists of several components:
- A web GUI to determine the size of PIPs basis before generating them
- A C++ code inside `emsa` that generates PIPs for a given molecule type
- `postemsa.py` that converts the output of the C++ program to Fortran code
for the PIPs
- (Optional) A Fortran program to perform the fitting

## Prerequisites
For generating PIPs

1. C++ compiler
2. Python3

For fitting potentials

3. Fortran 90 compiler
4. LAPACK library

## Major Improvements

- A web GUI `PIP_Molien_Calculator.html` is provided to compute the number
  of PIPs before generating them to help the user choose the polynomial order
- The C++ code runs 1-2 orders of magnitude faster
- Fast reverse-mode differentiation is included in the Fortran code
- The PIPs fitting basis can be pruned to a desired size

## Usage
Modify the input file `msa.inp`, then run `python3 msa_driver.py` to
generate the PIPs basis, and optionally fit the potential.
