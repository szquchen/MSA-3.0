#!/usr/bin/env python3
"""Run EMSA and generate a basis, or build and run a potential fit.

Usage: python3 msa_driver_new.py [msa.inp]
Outputs are written beside the input file; data paths are relative to it.
The fourth input record is the desired PIP count only (including p(0)).
Pruning always uses prune_sequential. Comment/blank lines are ignored.
"""

import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import shlex
import shutil
import subprocess

import postemsa
import molien_pip

ROOT = Path(__file__).resolve().parent


def finite_number(value):
    number = float(value.replace('D', 'e').replace('d', 'e'))
    if not math.isfinite(number):
        raise ValueError('numeric settings and training data must be finite')
    return number


@dataclass
class Settings:
    task: int
    counts: list
    degree: int
    desired_pips: int
    ng: int = 0
    morse_range: float = 2.0
    datafile: Path = None
    energy_weight: float = 1.0
    gradient_weight: float = 1.0

    @property
    def suffix(self):
        return ''.join(map(str, self.counts)) + f'_{self.degree}'


def read_input(path):
    records = []
    for line in path.read_text().splitlines():
        tokens = shlex.split(line, comments=True)
        if tokens:
            records.append(tokens)
            if len(records) == 5 and records[0] == ['2']:
                break  # Basis-only runs ignore everything after the Morse range.
    if len(records) < 4:
        raise ValueError('msa.inp needs task type, atom counts, maximum degree, and desired PIP count')

    def scalar(index):
        if len(records[index]) != 1:
            raise ValueError(f'input record {index+1} requires a single value')
        return records[index][0]

    settings = Settings(int(scalar(0)), [int(value) for value in records[1]],
                        int(scalar(2)), int(scalar(3)))
    if settings.desired_pips < 1:
        raise ValueError('desired PIP count must be a positive integer, including the constant polynomial')
    if settings.task not in (1, 2):
        raise ValueError('task type must be 1 (fit) or 2 (basis only)')
    if any(value < 1 for value in settings.counts) or sum(settings.counts) < 2 or settings.degree < 0:
        raise ValueError('positive atom counts totaling at least two atoms and nonnegative degree are required')
    if len('evpolyderiv' + settings.suffix) > 63:
        raise ValueError('molecule/degree label exceeds the Fortran identifier length limit')
    if settings.task == 2 and len(records) == 4:
        return settings
    if settings.task == 2:
        settings.morse_range = finite_number(scalar(4))
        if settings.morse_range <= 0:
            raise ValueError('Morse range must be positive')
        return settings
    if len(records) != 9:
        raise ValueError('fitting requires 9 nonblank input records, including the desired PIP count after degree')
    settings.morse_range = finite_number(scalar(4))
    settings.datafile = (path.parent / scalar(5)).resolve()
    settings.ng = int(scalar(6))
    settings.energy_weight = finite_number(scalar(7))
    settings.gradient_weight = finite_number(scalar(8))
    if settings.morse_range <= 0 or settings.energy_weight <= 0 or settings.gradient_weight < 0:
        raise ValueError('Morse range and energy weighting must be positive; gradient weighting must be nonnegative')
    return settings


def count_geometries(settings):
    """Validate the supplied extended XYZ records before running the toolchain."""
    count = 0
    with settings.datafile.open() as source:
        lines = enumerate(source, 1)

        def record():
            try:
                return next(lines)
            except StopIteration as exc:
                raise ValueError(f'{settings.datafile}: truncated geometry {count+1}') from exc

        for number, line in lines:
            if not line.strip():
                continue
            try:
                if int(line.strip()) != sum(settings.counts):
                    raise ValueError('atom count does not match the requested molecule')
                number, line = record()
                finite_number(line.split()[0])
                for atom in range(sum(settings.counts)):
                    number, line = record()
                    tokens = line.split()
                    if (settings.ng > 0):
                        required = 7
                    else:
                        required = 4
                    if len(tokens) < required:
                        raise ValueError(f'expected symbol and {required-1} coordinate/gradient values')
                    for token in tokens[1:required]:
                        finite_number(token)
            except (ValueError, IndexError) as exc:
                raise ValueError(f'{settings.datafile}:{number}: {exc}') from exc
            count += 1
    if count == 0:
        raise ValueError(f'{settings.datafile}: no training geometries')
    observations = count + 3*sum(settings.counts)*settings.ng
    if observations > 2147483647:
        raise ValueError('observation count exceeds the supported LAPACK integer range')
    return count


def run(command, cwd):
    print('+ ' + shlex.join(map(str, command)), flush=True)
    subprocess.run(list(map(str, command)), cwd=cwd, check=True)


def obtain_tables(settings, work):
    """Reuse a complete matching pair, or generate it in the run's emsa folder."""
    stub = 'MOL_' + '_'.join(map(str, [*settings.counts, settings.degree]))
    names = [stub+'.MONO', stub+'.POLY']
    local = tuple(work/name for name in names)
    if all(path.is_file() for path in local):
        print(f'Reusing {stub}.MONO and {stub}.POLY from {work}', flush=True)
        return local
    emsa_work = work/'emsa'
    cached = tuple(emsa_work/name for name in names)
    if all(path.is_file() for path in cached):
        print(f'Reusing {stub}.MONO and {stub}.POLY from {emsa_work}', flush=True)
    else:
        emsa_work.mkdir(exist_ok=True)
        run(['make', '-C', ROOT/'emsa'], work)
        run([ROOT/'emsa/msa', settings.degree, *settings.counts], emsa_work)
        if not all(path.is_file() for path in cached):
            raise ValueError(f'EMSA did not produce both tables for {stub}')
    # Copy a complete pair from one run; never mix partial tables from folders.
    for source, destination in zip(cached, local):
        shutil.copyfile(source, destination)
    return local


def prune_sequential(mono, poly, desired, datafile=None, morse_range=2.0):
    """Return (new_mono, new_poly) after retaining only poly[:desired].

    Keep every monomial reachable from the retained flag-2 rows, including
    intermediate factors used only by other monomials. Preserve row order
    and repeated references, and compact all monomial indices. Polynomial
    indices stay unchanged because the retained polynomials form a prefix.
    Input tables are not modified, even when desired equals len(poly).
    """
    if not 1 <= desired <= len(poly):
        raise ValueError(f'desired PIP count must be between 1 and {len(poly)}')
    if not mono or any(not row or row[0] not in (2, 3) for row in poly):
        raise ValueError('tail pruning requires a nonempty MONO table and POLY flags 2 or 3')
    postemsa.validate_tables(mono, poly, 'MONO', 'POLY')
    retained = poly[:desired]
    pending = [ref for row in retained if row[0] == 2 for ref in row[1:]]
    needed = set()
    while pending:
        index = pending.pop()
        if index in needed:
            continue
        needed.add(index)
        if mono[index][0] != 0:
            pending.extend(mono[index][1:])
    mapping = {old: new for new, old in enumerate(sorted(needed))}
    new_mono = [mono[old][:] if mono[old][0] == 0 else
                [mono[old][0]] + [mapping[ref] for ref in mono[old][1:]]
                for old in sorted(needed)]
    new_poly = [[2] + [mapping[ref] for ref in row[1:]] if row[0] == 2 else row[:]
                for row in retained]
    postemsa.validate_tables(new_mono, new_poly, 'pruned MONO', 'pruned POLY')
    return new_mono, new_poly


def drive(input_path, make_args=()):
    input_path = input_path.resolve()
    settings = read_input(input_path)
    counts, _ = molien_pip.molien_coefficients(settings.counts, settings.degree)
    total_pips = sum(counts)
    if settings.desired_pips > total_pips:
        raise ValueError(f'requested {settings.desired_pips} PIPs, but Molien gives only {total_pips} '
                         f'through degree {settings.degree} for atom counts {settings.counts}')
    print(f'Molien count: {total_pips}; requested PIPs: {settings.desired_pips}', flush=True)
    ne = count_geometries(settings) if settings.task == 1 else None
    work = input_path.parent
    mono_path, poly_path = obtain_tables(settings, work)
    mono, poly = postemsa.read_table(mono_path), postemsa.read_table(poly_path)
    nx = postemsa.validate_tables(mono, poly, mono_path, poly_path)
    natom = sum(settings.counts)
    if nx != natom*(natom-1)//2:
        raise ValueError('generated MONO variable count does not match atom counts')
    if len(poly) != total_pips:
        raise ValueError(f'{poly_path} contains {len(poly)} rows; expected the full Molien count '
                         f'{total_pips}. Supply an unpruned POLY table.')
    if settings.desired_pips < total_pips:
        mono, poly = prune_sequential(mono, poly, settings.desired_pips)
        postemsa.validate_tables(mono, poly, mono_path, poly_path)
        print(f'Pruned {total_pips} PIPs to {len(poly)}; {len(mono)} monomials retained', flush=True)
    suffix = settings.suffix
    basis_name = 'basis' + ''.join(map(str, settings.counts)) + f'_{len(poly)}'
    (work/f'{basis_name}.f90').write_text(postemsa.generate_module(mono, poly, nx, suffix, natom))
    print(f'Generated {basis_name}.f90 ({len(mono)} monomials, {len(poly)} polynomials)', flush=True)
    if settings.task == 2:
        return
    if max(len(mono), len(poly)) > 2147483647:
        raise ValueError('basis dimensions exceed supported Fortran integer range')
    (work/f'fit{suffix}.f90').write_text(postemsa.generate_fit(
        natom, nx, len(mono)-1, len(poly)-1, suffix, ne, settings.datafile,
        settings.morse_range, settings.ng, settings.energy_weight, settings.gradient_weight))
    (work/'pes_shell.f90').write_text(postemsa.generate_pes_shell(
        natom, nx, len(mono)-1, len(poly)-1, suffix, settings.morse_range))
    (work/'test.f90').write_text(postemsa.generate_test())
    run(['make', '-B', '-f', ROOT/'Makefile', *make_args, f'SUFFIX={suffix}', f'BASIS={basis_name}', 'fit.x', 'test.x'], work)
    run([work/'fit.x'], work)
    (work/'opt_nma').mkdir(exist_ok=True)
    for name in ('pes_shell.f90', f'{basis_name}.f90', 'coeff.dat'):
        shutil.copy2(work/name, work/'opt_nma'/name)
    print()
    print("Go to folder opt_nma for geometry optimization and normal mode analysis")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', nargs='?', default='msa.inp', type=Path)
    parser.add_argument('--make-arg', action='append', default=[], metavar='NAME=VALUE',
                        help='Fortran make variable override, e.g. FC=gfortran (repeatable)')
    args = parser.parse_args(argv)
    if any('=' not in value or value.startswith('-') for value in args.make_arg):
        parser.error('--make-arg requires a make variable assignment')
    try:
        drive(args.input, args.make_arg)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'{parser.prog}: error: {exc}\n')


if __name__ == '__main__':
    main()
