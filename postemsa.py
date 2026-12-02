#!/usr/bin/env python3
"""Convert EMSA MONO/POLY tables to a Fortran basis and gradient module.

Usage: python3 postemsa.py 4 1 5
Reads MOL_4_1_5.MONO and MOL_4_1_5.POLY from the current directory
and writes basis41_5.f90, pes_shell.f90, and test.f90.
The final argument is the maximum degree;
all preceding arguments are atom counts. Only the Python standard library
is required. Fortran uses REAL(real64) from ISO_FORTRAN_ENV; callers must
use the same kind for input arrays, coefficients, and output arrays.
The generated deriv_rev<SUFFIX>(c,m,p,xyz,r,g,a) evaluates Cartesian
energy gradients using a reverse pass over the supplied basis tables.
The generated evpolyderiv<SUFFIX>(ix,xyz,a,m,p,dp) evaluates one Cartesian
derivative of every polynomial, with ix numbered from 1 through 3*Natom.
Each basis module also includes get_morse; no separate Morse module is needed.
"""

import argparse
from pathlib import Path
from string import Template
from typing import List


def read_table(path: Path) -> List[List[int]]:
    """Read integer records, rejecting blank rows to preserve table indices."""
    rows = []
    with path.open(encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            try:
                row = [int(token) for token in line.split()]
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: expected integers") from exc
            if len(row) < 2:
                raise ValueError(f"{path}:{line_number}: expected a flag and data")
            rows.append(row)
    if not rows:
        raise ValueError(f"{path}: empty table")
    return rows


def validate_tables(mono, poly, mono_path, poly_path):
    """Check row shapes and references before producing any output."""
    nx = len(mono[0]) - 1
    for index, (flag, *values) in enumerate(mono):
        error = None
        if flag == 0:
            if len(values) != nx or any(value < 0 for value in values):
                error = f"expected {nx} nonnegative exponents"
        elif any(value < 0 or value >= index for value in values):
            error = "monomial references must point to earlier rows"
        if error:
            raise ValueError(f"{mono_path}:{index + 1}: {error}")
    if mono[0][0] != 0:
        raise ValueError(f"{mono_path}: first row must contain exponents (flag 0)")
    for index, (flag, *values) in enumerate(poly):
        if flag == 2:
            if any(value < 0 or value >= len(mono) for value in values):
                raise ValueError(f"{poly_path}:{index + 1}: invalid monomial reference")
        elif len(values) < 2 or any(value < 0 or value >= index for value in values):
            raise ValueError(
                f"{poly_path}:{index + 1}: decomposition requires two factors "
                "and references to earlier polynomial rows"
            )
    return nx


def assignment(target, terms):
    """Wrap at operator boundaries within Fortran's 132-column limit.

    Each term includes its leading operator, except the first. Very long
    expressions are split into sequential assignments to avoid exceeding
    the Fortran continuation limit while preserving evaluation order.
    """
    prefix = f"    {target} = "
    line = prefix
    lines = []
    continuations = 0
    for term in terms:
        if len(line) + len(term) > 128:
            if continuations == 200:
                lines.append(line)
                line = prefix + target
                continuations = 0
            else:
                lines.append(line + " &")
                line = "      & "
                continuations += 1
        line += term
    lines.append(line)
    return "\n".join(lines)


def monomial_terms(row):
    flag, *values = row
    if flag == 0:
        factors = [
            f"morse({index})" + (f"**{power}" if power != 1 else "")
            for index, power in enumerate(values, 1) if power
        ]
    else:
        factors = [f"m({index})" for index in values]
    if not factors:
        return ["1.0_real64"]
    return [factors[0]] + ["*" + factor for factor in factors[1:]]


def polynomial_terms(row):
    flag, *values = row
    if flag == 2:
        return [f"m({values[0]})"] + [f" + m({index})" for index in values[1:]]
    return [f"p({values[0]})*p({values[1]})"] + [
        f" - p({index})" for index in values[2:]
    ]


def adjoint_update(target, factors, subtract=False):
    """Accumulate one chain-rule contribution without dividing by a value."""
    operator = " - " if subtract else " + "
    return assignment(target, [target, operator + factors[0]] + [
        "*" + factor for factor in factors[1:]
    ])


def reverse_polynomials(poly):
    """Traverse the polynomial graph backwards; repeated edges accumulate."""
    lines = []
    for index in range(len(poly) - 1, -1, -1):
        flag, *values = poly[index]
        seed = f"bp({index})"
        if flag == 2:
            for value in values:
                lines.append(adjoint_update(f"bm({value})", [seed]))
        else:
            left, right, *corrections = values
            lines.append(adjoint_update(f"bp({left})", [seed, f"p({right})"]))
            lines.append(adjoint_update(f"bp({right})", [seed, f"p({left})"]))
            for value in corrections:
                lines.append(adjoint_update(f"bp({value})", [seed], subtract=True))
    return "\n".join(lines)


def monomial_factors(row):
    """Return (adjoint target, factor value, local derivative) triples."""
    flag, *values = row
    if flag != 0:
        return [(f"bm({value})", f"m({value})", []) for value in values]
    factors = []
    for index, power in enumerate(values, 1):
        if power == 0:
            continue
        value = f"morse({index})"
        derivative = []
        if power > 1:
            derivative = [f"{power}.0_real64", value if power == 2 else f"{value}**{power - 1}"]
            value += f"**{power}"
        factors.append((f"b_morse({index})", value, derivative))
    return factors


def reverse_monomials(mono):
    """Emit division-free product rules in linear work per monomial row.

    One- and two-factor products need no scratch arrays. Longer products
    use prefix products and a running reverse contribution, including when
    factors repeat or evaluate to zero.
    """
    lines = []
    for index in range(len(mono) - 1, -1, -1):
        factors = monomial_factors(mono[index])
        seed = f"bm({index})"
        if len(factors) <= 2:
            for position, (target, _, derivative) in enumerate(factors):
                others = [value for offset, (_, value, _) in enumerate(factors) if offset != position]
                lines.append(adjoint_update(target, [seed] + others + derivative))
        else:
            lines.append("    prefix(0) = 1.0_real64")
            for position, (_, value, _) in enumerate(factors[:-1], 1):
                lines.append(assignment(f"prefix({position})", [f"prefix({position - 1})", "*" + value]))
            lines.append(f"    tail = {seed}")
            for position in range(len(factors) - 1, -1, -1):
                target, value, derivative = factors[position]
                lines.append(adjoint_update(target, ["tail", f"prefix({position})"] + derivative))
                if position:
                    lines.append(assignment("tail", ["tail", "*" + value]))
    return "\n".join(lines)


def generate_reverse(mono, poly, nx, natom, suffix):
    """Reverse V = dot_product(c,p) through p, m, Morse, and distances."""
    nm, np = len(mono) - 1, len(poly) - 1
    max_factors = max(len(monomial_factors(row)) for row in mono)
    scratch = ""
    if max_factors > 2:
        scratch = f"    real(real64)::prefix(0:{max_factors - 1}),tail\n"
    header = f"""
  ! m, p, and r must come from the same xyz and a as the forward evaluation.
  ! g is dV/dxyz in x1,y1,z1,x2,y2,z2,... order (not the force).
  subroutine deriv_rev{suffix}(c,m,p,xyz,r,g,a)
    implicit none
    real(real64),intent(in)::c(0:{np}),m(0:{nm}),p(0:{np})
    real(real64),intent(in)::xyz(3,{natom}),r({natom},{natom}),a
    real(real64),intent(out)::g({3 * natom})
    real(real64)::bp(0:{np}),bm(0:{nm}),b_morse({nx}),morse({nx})
    real(real64)::pair_gradient(3),scale
{scratch}    integer::i,j,k

    if (.not. (a > 0.0_real64)) error stop 'deriv_rev: a must be positive'
    k = 0
    do i=1,{natom}-1
      do j=i+1,{natom}
        if (.not. (r(i,j) > 0.0_real64)) error stop 'deriv_rev: pair distances must be positive'
        k = k + 1
        morse(k) = exp(-r(i,j)/a)
      end do
    end do

    bp = c
    bm = 0.0_real64
    b_morse = 0.0_real64

    ! Reverse the polynomial graph.
"""
    footer = f"""

    ! d(morse)/dr = -morse/a; dr/dxyz_i = (xyz_i-xyz_j)/r.
    g = 0.0_real64
    k = 0
    do i=1,{natom}-1
      do j=i+1,{natom}
        k = k + 1
        scale = -b_morse(k)*morse(k)/a/r(i,j)
        pair_gradient = scale*(xyz(:,i)-xyz(:,j))
        g(3*i-2:3*i) = g(3*i-2:3*i) + pair_gradient
        g(3*j-2:3*j) = g(3*j-2:3*j) - pair_gradient
      end do
    end do
  end subroutine deriv_rev{suffix}
"""
    return (header + reverse_polynomials(poly) + "\n\n    ! Reverse the monomial graph.\n"
            + reverse_monomials(mono) + footer)


def generate_poly_derivative(mono, poly, nx, natom, suffix):
    """Generate one column of the polynomial Cartesian Jacobian."""
    nm, np = len(mono) - 1, len(poly) - 1
    header = f"""
  ! dp(i) = partial p(i)/partial xyz(component,atom), at fixed a.
  ! ix = 3*(atom-1)+component; dp has the same zero-based bounds as p.
  ! m and p must be evaluated at this same xyz and a.
  subroutine evpolyderiv{suffix}(ix,xyz,a,m,p,dp)
    implicit none
    integer,intent(in)::ix
    real(real64),intent(in)::xyz(3,{natom}),a
    real(real64),intent(in)::m(0:{nm}),p(0:{np})
    real(real64),intent(out)::dp(0:{np})
    real(real64)::morse({nx}),d_morse({nx}),dm(0:{nm})
    real(real64)::distance,delta(3),product
    integer::atom,component,i,j,k

    if (ix < 1 .or. ix > {3*natom}) error stop 'evpolyderiv: ix outside Cartesian coordinate range'
    if (.not. (a > 0.0_real64)) error stop 'evpolyderiv: a must be positive'
    atom = (ix-1)/3 + 1
    component = mod(ix-1,3) + 1
    d_morse = 0.0_real64
    k = 0
    do i=1,{natom}-1
      do j=i+1,{natom}
        k = k + 1
        delta = xyz(:,i)-xyz(:,j)
        distance = norm2(delta)
        if (.not. (distance > 0.0_real64)) error stop 'evpolyderiv: pair distances must be positive'
        morse(k) = exp(-distance/a)
        if (atom == i) d_morse(k) = -morse(k)/a*(delta(component)/distance)
        if (atom == j) d_morse(k) = morse(k)/a*(delta(component)/distance)
      end do
    end do
    dm = 0.0_real64

    ! Forward product rules, without division by any monomial or Morse value.
"""
    lines = []
    for index, row in enumerate(mono):
        factors = monomial_factors(row)
        if not factors:
            continue
        lines.append("    product = 1.0_real64")
        for target, value, derivative in factors:
            tangent = target.replace("b_morse(", "d_morse(").replace("bm(", "dm(")
            lines.append(assignment(f"dm({index})", [f"dm({index})", "*" + value,
                " + product", "*" + tangent] + ["*" + factor for factor in derivative]))
            lines.append(assignment("product", ["product", "*" + value]))
    lines.append("\n    ! Propagate the selected coordinate derivative through the polynomials.")
    for index, (flag, *values) in enumerate(poly):
        if flag == 2:
            terms = [f"dm({values[0]})"] + [f" + dm({value})" for value in values[1:]]
        else:
            left, right, *corrections = values
            terms = [f"dp({left})*p({right})", f" + p({left})*dp({right})"]
            terms += [f" - dp({value})" for value in corrections]
        lines.append(assignment(f"dp({index})", terms))
    return header + "\n".join(lines) + f"\n  end subroutine evpolyderiv{suffix}\n\n"


def generate_morse():
    """Embed the molecule-independent Morse transform in each basis module."""
    return """  subroutine get_morse(xyz,r,morse,a)
    real(real64),dimension(:,:),intent(in)::xyz ! size (3,natom)
    real(real64),dimension(size(xyz,2)*(size(xyz,2)-1)/2),intent(out)::morse
    real(real64),dimension(size(xyz,2),size(xyz,2)),intent(out)::r
    integer::i,j,k,natm
    real(real64),intent(in)::a ! same length unit as xyz; usually between 2.0 and 3.0

    if (size(xyz,1) /= 3) error stop 'get_morse: xyz must have three rows'
    if (.not. (a > 0.0_real64)) error stop 'get_morse: a must be positive'
    natm = size(xyz,2)
    r = 0.0_real64
    k = 1
    do i=1,natm-1
       do j=i+1,natm
          r(i,j) = norm2(xyz(:,i)-xyz(:,j))
          r(j,i) = r(i,j)
          morse(k) = r(i,j)
          k = k + 1
       end do
    end do

    do i=1,size(morse)
       morse(i) = exp(-morse(i) / a)
    end do

    return
  end subroutine get_morse
"""


def generate_module(mono, poly, nx, suffix, natom):
    """Generate the same basis evaluation operations as postemsa.pl."""
    nm, np = len(mono) - 1, len(poly) - 1
    # Suffix the module, all procedures, and their calls.
    header = f"""module basis{suffix}
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none

contains
  function emsav{suffix}(morse,c) result(v)
    implicit none
    real(real64),dimension(1:{nx}),intent(in)::morse
    real(real64),dimension(0:{np}),intent(in)::c
    real(real64)::v
    real(real64),dimension(0:{np})::p

    call bemsav{suffix}(morse,p)
    v = dot_product(p,c)
  end function emsav{suffix}

  subroutine bemsav{suffix}(morse,p)
    implicit none
    real(real64),dimension(1:{nx}),intent(in)::morse
    real(real64),dimension(0:{np}),intent(out)::p
    real(real64),dimension(0:{nm})::m

    call evmono{suffix}(morse,m)
    call evpoly{suffix}(m,p)
  end subroutine bemsav{suffix}

  subroutine evmono{suffix}(morse,m)
    implicit none
    real(real64),dimension(1:{nx}),intent(in)::morse
    real(real64),dimension(0:{nm}),intent(out)::m

"""
    monomials = "\n".join(
        assignment(f"m({index})", monomial_terms(row))
        for index, row in enumerate(mono)
    )
    middle = f"""
  end subroutine evmono{suffix}

  subroutine evpoly{suffix}(m,p)
    implicit none
    real(real64),dimension(0:{nm}),intent(in)::m
    real(real64),dimension(0:{np}),intent(out)::p

"""
    polynomials = "\n".join(
        assignment(f"p({index})", polynomial_terms(row))
        for index, row in enumerate(poly)
    )
    return header + monomials + middle + polynomials + f"""
  end subroutine evpoly{suffix}
""" + generate_reverse(mono, poly, nx, natom, suffix) + generate_poly_derivative(
        mono, poly, nx, natom, suffix) + generate_morse() + f"end module basis{suffix}\n"


def generate_pes_shell(natom, nx, nm, np, suffix, morse_range=2.0):
    """Generate the example PES interface with table-specific dimensions."""
    return f"""module pes_shell
  use, intrinsic :: iso_fortran_env, only: real64
  use basis{suffix}, only: evmono{suffix}, evpoly{suffix}, deriv_rev{suffix}
  use basis{suffix}, only: get_morse
  implicit none
  private
  public :: pes_init, f, g, grad_fd, pot_grad, Hessian, natom, auang
  integer,parameter :: natom={natom}
  real(real64) :: coeff(0:{np})
  real(real64),parameter :: auang=0.5291772105_real64
  ! Must match the Morse length used to fit the coefficients (bohr here).
  real(real64),parameter :: a0={float(morse_range):.17e}_real64
  logical :: initialized=.false.

contains
  !===================================!
  ! Initializes the potential surface !
  !===================================!
  subroutine pes_init(filename)
    character(len=*),intent(in),optional :: filename
    character(len=:),allocatable :: path
    integer :: unit,ios,i

    path = 'coeff.dat'
    if (present(filename)) path = filename
    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'pes_init: cannot open coefficient file'
    ! One coefficient per record, ordered from p(0) through p({np}).
    do i=0,{np}
      read(unit,*,iostat=ios) coeff(i)
      if (ios /= 0) error stop 'pes_init: missing or invalid coefficient'
    end do
    close(unit)
    initialized = .true.
  end subroutine pes_init

  !=============================================!
  ! Forward pass: evaluate m and p from xyz     !
  !  xyz(3,Natom): Carteian coordinates in bohr !
  !=============================================!
  subroutine forward(xyz,r,m,p)
    real(real64),intent(in) :: xyz(:,:)
    real(real64),intent(out) :: r(natom,natom),m(0:{nm}),p(0:{np})
    real(real64) :: morse_values({nx})

    if (.not. initialized) error stop 'pes_shell: call pes_init first'
    call get_morse(xyz,r,morse_values,a0)
    call evmono{suffix}(morse_values,m)
    call evpoly{suffix}(m,p)
  end subroutine forward

  !=============================================!
  ! Calculate potential energy                  !
  !  xyz(3*Natom): Carteian coordinates in bohr !
  !  Returns energy in hartree                  !
  !=============================================!
  function f(x) result(v)
    real(real64),intent(in) :: x(:)
    real(real64) :: xyz(3,natom)
    real(real64) :: v,r(natom,natom),m(0:{nm}),p(0:{np})

    xyz = reshape(x, (/3,natom/))
    call forward(xyz,r,m,p)
    v = dot_product(coeff,p)
  end function f

  !=============================================!
  ! Calculate gradient with fast reverse mode   !
  !  xyz(3*Natom): Carteian coordinates in bohr !
  !  Returns g(3*Natom) in hartree/bohr         !
  !=============================================!
  function g(x) result(gradient)
    real(real64),intent(in) :: x(:)
    real(real64) :: xyz(3,natom)
    real(real64) :: gradient(3*natom),r(natom,natom),m(0:{nm}),p(0:{np})

    if (size(x) /= 3*natom) error stop 'pes_shell: wrong x shape'
    xyz = reshape(x, (/3,natom/))
    call forward(xyz,r,m,p)
    call deriv_rev{suffix}(coeff,m,p,xyz,r,gradient,a0)
  end function g

  !===========================================!
  ! Calculate both energy and gradient        !
  ! (Slightly more efficient than separate    !
  ! evaluation; only need 1 forward pass)     !
  !===========================================!
  subroutine pot_grad(x, pot, grad)
    real(real64),intent(in) :: x(:)
    real(real64) :: xyz(3,natom)
    real(real64) :: grad(3*natom),r(natom,natom),m(0:{nm}),p(0:{np}),pot

    if (size(x) /= 3*natom) error stop 'pes_shell: wrong x shape'
    xyz = reshape(x, (/3,natom/))
    call forward(xyz,r,m,p)
    pot = dot_product(coeff,p)
    call deriv_rev{suffix}(coeff,m,p,xyz,r,grad,a0)
  end subroutine pot_grad

  !===========================================!
  ! Calculate gradient with finite difference !
  ! (TEST ONLY)                               !
  !===========================================!
  subroutine grad_fd(x,gradient)
    real(real64),intent(in) :: x(:)
    real(real64),intent(out) :: gradient(3*natom)
    real(real64) :: xt(3*natom),ef,eb
    real(real64),parameter :: eps=0.001_real64
    integer :: i

    if (size(x) /= 3*natom) error stop 'grad_fd: wrong x shape'

    do i=1,3*natom
      xt = x
      xt(i) = x(i) + eps
      ef = f(xt)
      xt(i) = x(i) - eps
      eb = f(xt)
      gradient(i) = (ef-eb)/(2.0_real64*eps)
    end do
  end subroutine grad_fd

  !=======================================!
  ! Calculate Hessian matrix using finite !
  ! difference of analytical gradient     !
  !=======================================!
  subroutine Hessian(x,H)
    real(real64),intent(in) :: x(:)
    real(real64),intent(out) :: H(3*natom,3*natom)
    real(real64),dimension(3*natom) :: xt,g1f,g2f,g1b,g2b
    real(real64),parameter :: eps=0.001_real64
    integer :: i

    do i=1,3*natom
      xt=x; xt(i)=xt(i)+2.0_real64*eps; g2f=g(xt)
      xt=x; xt(i)=xt(i)+1.0_real64*eps; g1f=g(xt)
      xt=x; xt(i)=xt(i)-1.0_real64*eps; g1b=g(xt)
      xt=x; xt(i)=xt(i)-2.0_real64*eps; g2b=g(xt)

      H(:,i) = (-g2f+8.0_real64*g1f-8.0_real64*g1b+g2b) / (12.0_real64*eps)
    end do
    H = (H + transpose(H)) * 0.5_real64
  end subroutine Hessian

end module pes_shell
"""


def generate_test():
    """Generate the unsuffixed geometry comparison and timing driver."""
    return """! Usage: ./test.x geometry.xyz [coeff.dat] [iterations]
! Input: atom count, reference energy, then symbol, xyz, reference gradient.
! Coordinates are in angstrom; energy in hartree; gradients in hartree/bohr.
program main
  use, intrinsic :: iso_fortran_env, only: real64
  use pes_shell, only: pes_init, f, g, grad_fd, natom, auang
  implicit none
  real(real64) :: v,x(3*natom),g_fd(3*natom),g_rev(3*natom)
  real(real64) :: start,finish
  integer :: i,natm,ntest,ios,input_unit,output_unit,dot,slash
  character(len=16) :: symb
  character(len=:),allocatable :: fname,bname,coeff_file,arg

  if (command_argument_count() < 1 .or. command_argument_count() > 3) &
    error stop 'Usage: ./test.x geometry.xyz [coeff.dat] [iterations]'
  call argument(1,fname)
  coeff_file = 'coeff.dat'
  if (command_argument_count() >= 2) call argument(2,coeff_file)
  ntest = 10000
  if (command_argument_count() == 3) then
    call argument(3,arg)
    read(arg,*,iostat=ios) ntest
    if (ios /= 0) error stop 'iterations must be a positive integer'
    if (ntest < 1) error stop 'iterations must be a positive integer'
  end if

  call pes_init(coeff_file)
  open(newunit=input_unit,file=fname,status='old',action='read',iostat=ios)
  if (ios /= 0) error stop 'cannot open geometry file'
  read(input_unit,*,iostat=ios) natm
  if (ios /= 0) error stop 'invalid atom count'
  if (natm /= natom) error stop 'atom count does not match generated basis'
  read(input_unit,*,iostat=ios)
  if (ios /= 0) error stop 'invalid reference energy'
  do i=1,natom
    read(input_unit,*,iostat=ios) symb,x(3*i-2:3*i)
    if (ios /= 0) error stop 'expected symbol and coordinates'
  end do
  close(input_unit)
  x = x/auang

  call cpu_time(start)
  do i=1,ntest
    v = f(x)
  end do
  call cpu_time(finish)
  write(*,'(I10,A,F14.6)') ntest,' energy calls (s): ',finish-start

  call cpu_time(start)
  do i=1,ntest
    call grad_fd(x,g_fd)
  end do
  call cpu_time(finish)
  write(*,'(I10,A,F14.6)') ntest,' finite diff g calls (s): ',finish-start

  call cpu_time(start)
  do i=1,ntest
    g_rev = g(x)
  end do
  call cpu_time(finish)
  write(*,'(I10,A,F14.6)') ntest,' reverse g calls (s): ',finish-start

  dot = index(fname,'.',back=.true.)
  slash = index(fname,'/',back=.true.)
  bname = fname
  if (dot > slash+1) bname = fname(:dot-1)
  ! Avoid overwriting input when it is itself named with an .out extension.
  if (bname//'.out' == fname) bname = fname
  open(newunit=output_unit,file=bname//'.out',status='replace',action='write',iostat=ios)
  if (ios /= 0) error stop 'cannot open output file'
  write(output_unit,'(A)') '# E_fit (hartree)'
  write(output_unit,'(F20.10)') v
  write(output_unit,'(A)') '# Grad_FD (hartree/bohr)  Grad_Rev'
  do i=1,3*natom
    write(output_unit,'(2F20.10)') g_fd(i),g_rev(i)
  end do
  close(output_unit)
  write(*,'(A,ES14.6)') 'Max |Grad_FD - Grad_Rev|: ',maxval(abs(g_fd-g_rev))

contains
  subroutine argument(number,value)
    integer,intent(in) :: number
    character(len=:),allocatable,intent(out) :: value
    integer :: length
    call get_command_argument(number,length=length)
    allocate(character(len=length) :: value)
    call get_command_argument(number,value)
  end subroutine argument
end program main
"""


def generate_fit(natom, nx, nm, np, suffix, ne, datafile, morse_range,
                 ng, energy_weight, gradient_weight):
    """Generate the weighted LAPACK fit using already evaluated m and p."""
    # Split path literals to respect free-form Fortran line lengths.
    path = str(datafile)
    chunks = [path[i:i+60].replace("'", "''") for i in range(0, len(path), 60)]
    literal = " // &\n".join("    '" + chunk + "'" for chunk in chunks)
    template = Template((Path(__file__).resolve().parent/'templates/fit.f90.in').read_text())
    return template.substitute(
        SUFFIX=suffix, NATOM=natom, NX=nx, NM=nm, NP=np, NCOEFF=np+1, NE=ne,
        NG=ng, DATAFILE=literal,
        MORSE_RANGE=f'{float(morse_range):.17e}_real64',
        ENERGY_WEIGHT=f'{float(energy_weight):.17e}_real64',
        GRADIENT_WEIGHT=f'{float(gradient_weight):.17e}_real64',
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "numbers", nargs="+", type=int, metavar="N",
        help="atom counts followed by the maximum polynomial degree (e.g. 4 1 5)",
    )
    args = parser.parse_args(argv)
    if len(args.numbers) < 2:
        parser.error("supply at least one atom count followed by the maximum degree")
    *counts, degree = args.numbers
    if any(count <= 0 for count in counts) or degree < 0:
        parser.error("atom counts must be positive and the maximum degree nonnegative")
    suffix = "".join(map(str, counts)) + f"_{degree}"
    if len("evpolyderiv" + suffix) > 63:
        parser.error("molecule/degree label exceeds the Fortran identifier length limit")
    stub = "MOL_" + "_".join(map(str, args.numbers))
    mono_path, poly_path = Path(stub + ".MONO"), Path(stub + ".POLY")
    output = Path(f"basis{suffix}.f90")
    try:
        mono, poly = read_table(mono_path), read_table(poly_path)
        nx = validate_tables(mono, poly, mono_path, poly_path)
        natom = sum(counts)
        if nx != natom * (natom - 1) // 2:
            raise ValueError(f"{mono_path}: {nx} variables do not match the {natom} atoms' pair count")
        output.write_text(generate_module(mono, poly, nx, suffix, natom), encoding="utf-8")
        Path("pes_shell.f90").write_text(
            generate_pes_shell(natom, nx, len(mono) - 1, len(poly) - 1, suffix), encoding="utf-8")
        Path("test.f90").write_text(generate_test(), encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: error: {exc}\n")
    print(f"Wrote {output} ({nx} variables, {len(mono)} monomials, {len(poly)} polynomials)")
    print("Wrote pes_shell.f90 and test.f90")


if __name__ == "__main__":
    main()
