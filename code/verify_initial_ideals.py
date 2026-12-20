"""Exact grevlex pivot certificates without a Groebner basis routine.

Run from any directory. --write regenerates the two exponent lists.
Each pivot is realized by a rational combination of generator multiples.
Matching the quotient Hilbert series proves completeness in every degree.
"""
import argparse
import json
from math import comb, gcd
from pathlib import Path
from egas_low_price_generators import hnum, z
from sympy import Poly, QQ

ROOT = Path(__file__).resolve().parents[1] / "results"


def insert(row, pivots):
    # Fixed degree: minimizing the packed integer is leading in grevlex.
    while row:
        key = min(row)
        if key not in pivots:
            pivots[key] = row
            return
        other = pivots[key]
        g = gcd(row[key], other[key])
        a, b = other[key] // g, row[key] // g
        row = {k: a*v for k, v in row.items()}
        for k, v in other.items():
            row[k] = row.get(k, 0) - b*v
            if not row[k]:
                del row[k]


def exponents(key):
    return tuple((key >> (4*i)) & 15 for i in range(16))


def check(m, write):
    data = json.loads((ROOT / f"egas_low_price_gen{m}.json").read_text())
    target = {4: 85, 6: 327}[m]
    variables = [1 << (4*i) for i in range(16)]
    prev, minimal = {}, []
    for d in range(2, 5):  # four bits per exponent, no carries
        pivots = {}
        for row in prev.values():
            for x in variables:
                insert({k+x: v for k, v in row.items()}, pivots)
        for f in (data[f"gen{d}"] if d <= 3 else []):
            p = Poly(f, *z, domain=QQ).clear_denoms(convert=True)[1]
            if p.total_degree() != d or not p.is_homogeneous:
                raise ValueError(f)
            insert({sum(a*x for a, x in zip(e, variables)): int(c)
                    for e, c in p.terms()}, pivots)
        new = [key for key in sorted(pivots)
               if not any(a and key-x in prev for a, x in zip(exponents(key), variables))]
        minimal.extend(map(exponents, new))
        print(f"m={m} degree={d} rank={len(pivots)} new={len(new)}")
        prev = pivots
        if len(minimal) >= target:
            break
    if len(minimal) != target or target != data["groebner_count"]:
        raise ValueError("unexpected leading ideal size")
    numerator = hnum(tuple(minimal))
    def dim(n):
        return m*comb(n+3, 3)*(n+1)**2 - (m-1)*(n+1)**4
    # Higher coefficients vanish by the 16th finite difference.
    expected = [sum((-1)**j*comb(16, j)*dim(i-j) for j in range(i+1))
                for i in range(16)]
    while expected and not expected[-1]:
        expected.pop()
    if list(numerator) != expected or expected != data["hilbert_numerator"]:
        raise ValueError("Hilbert series mismatch")
    path = ROOT / f"initial_ideal_{m}.json"
    obj = dict(order="grevlex", variables=list(map(str, z)),
               hilbert_numerator=expected, exponents=list(map(list, minimal)))
    if write:
        path.write_text(json.dumps(obj, indent=None).replace("], [", "],\n [") + "\n")
    if json.loads(path.read_text()) != obj:
        raise ValueError("certificate mismatch")
    print(f"{path.name}: {target} minimal monomials, Hilbert series verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for size in (4, 6):
        check(size, args.write)
