#!/usr/bin/env python3
"""
Molien series for permutationally invariant polynomials (PIPs).

The group S_n1 x S_n2 x ... permutes like atoms; it acts on the N(N-1)/2
internuclear (Morse) variables y_ij by permuting atom pairs. The Molien series

    M(t) = (1/|G|) sum_g  prod_k (1 - t^k)^(-c_k(g)),

with c_k(g) the number of k-cycles of g on atom pairs, gives the number of
linearly independent PIPs of each degree.

Pure Python, no dependencies.

Usage examples:
    python3 molien_pip.py 4 1                  # A4B (e.g. CH4), degrees 0..8
    python3 molien_pip.py 2 1 --max-degree 10  # A2B (e.g. H2O)
    python3 molien_pip.py 4 --primaries 1 2 2 3 3 4
        # A4, also print the secondary-invariant numerator for those primary degrees
"""
import argparse
import itertools
from collections import Counter
from fractions import Fraction


def cycle_types_on_pairs(groups):
    """Return Counter{cycle type on atom pairs: number of group elements}, and |G|."""
    blocks, off = [], 0
    for n in groups:
        blocks.append(list(range(off, off + n)))
        off += n
    natoms = off
    pairs = list(itertools.combinations(range(natoms), 2))
    index = {p: i for i, p in enumerate(pairs)}

    counts, order = Counter(), 0
    for combo in itertools.product(*[itertools.permutations(b) for b in blocks]):
        g = list(range(natoms))
        for b, pb in zip(blocks, combo):
            for a, c in zip(b, pb):
                g[a] = c
        image = [index[tuple(sorted((g[i], g[j])))] for i, j in pairs]
        seen, cyc = set(), []
        for s in range(len(pairs)):
            if s in seen:
                continue
            length, x = 0, s
            while x not in seen:
                seen.add(x)
                x = image[x]
                length += 1
            cyc.append(length)
        counts[tuple(sorted(cyc))] += 1
        order += 1
    return counts, order


def molien_coefficients(groups, max_degree):
    counts, order = cycle_types_on_pairs(groups)
    total = [Fraction(0)] * (max_degree + 1)
    for cyc, mult in counts.items():
        # power series of prod_k 1/(1 - t^k)
        s = [1] + [0] * max_degree
        for k in cyc:
            for d in range(k, max_degree + 1):
                s[d] += s[d - k]
        for d in range(max_degree + 1):
            total[d] += Fraction(mult * s[d], order)
    assert all(x.denominator == 1 for x in total)
    return [int(x) for x in total], order


def label(groups):
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    return "".join(letters[i] + (str(n) if n > 1 else "") for i, n in enumerate(groups))


def main():
    ap = argparse.ArgumentParser(description="Molien series for PIP bases.")
    ap.add_argument("groups", type=int, nargs="+",
                    help="sizes of the sets of like atoms, e.g. '4 1' for A4B")
    ap.add_argument("--max-degree", type=int, default=8)
    ap.add_argument("--primaries", type=int, nargs="+",
                    help="degrees of a candidate set of primary invariants; prints "
                         "the numerator M(t) * prod(1 - t^d), i.e. secondary-invariant degrees")
    args = ap.parse_args()

    groups = args.groups
    npairs = sum(groups) * (sum(groups) - 1) // 2
    coeffs, order = molien_coefficients(groups, args.max_degree)

    print(f"Molecule type {label(groups)}: |G| = {order}, {npairs} internuclear variables")
    print(f"{'degree':>6} {'# PIPs':>10} {'cumulative':>12}")
    cum = 0
    for d, c in enumerate(coeffs):
        cum += c
        print(f"{d:>6} {c:>10} {cum:>12}")

    if args.primaries:
        p = coeffs[:]
        for k in args.primaries:
            p = [p[d] - (p[d - k] if d >= k else 0) for d in range(len(p))]
        terms = [f"{c}*t^{d}" if d else str(c) for d, c in enumerate(p) if c]
        print("\nNumerator for primaries of degrees", args.primaries, "(up to max degree):")
        print("  " + " + ".join(terms))
        prod = 1
        for k in args.primaries:
            prod *= k
        if len(args.primaries) == npairs:
            print(f"  expected number of secondaries = prod(d_i)/|G| = {prod}/{order} = {Fraction(prod, order)}")
        if any(c < 0 for c in p):
            print("  (negative coefficients: these degrees cannot be a valid set of primaries)")
        print("  (increase --max-degree if the numerator may continue past it)")


if __name__ == "__main__":
    main()
