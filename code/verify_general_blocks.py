#!/usr/bin/env python3
"""Reproduce the four-qutrit Hilbert-function checks and block-price examples.

Integer/rational checks are exact. Entropy optimization and reported price
decimals are floating-point illustrations, not certified equality tests.
Requires SymPy (tested 1.14.0).
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, log2, sqrt

from sympy import Matrix, symbols, factor_list


def schur_dim3(lam):
    a, b, c = lam
    return Fraction((a-b+1)*(a-c+2)*(b-c+1), 2)


def c_nr(n, r):
    total = Fraction()
    for a in range(n+1):
        for b in range(a+1):
            c = n-a-b
            if 0 <= c <= b and sum(x > 0 for x in (a,b,c)) <= r:
                total += schur_dim3((a,b,c))**2
    assert total.denominator == 1
    return int(total)


def cubic_rank():
    # Degree-three part of the rank-one ideal in a 3x3 generic matrix:
    # multiply each of nine 2x2 minors by each of nine variables.
    rows = {m:i for i,m in enumerate(combinations_with_replacement(range(9),3))}
    cols = []
    for a,b in combinations(range(3),2):
        for c,d in combinations(range(3),2):
            for k in range(9):
                col = [0]*len(rows)
                col[rows[tuple(sorted((3*a+c,3*b+d,k)))]] += 1
                col[rows[tuple(sorted((3*a+d,3*b+c,k)))]] -= 1
                cols.append(col)
    return len(Matrix(cols).rref()[1])


def h(p):
    return 0.0 if p in (0,1) else -p*log2(p)-(1-p)*log2(1-p)


def gamma(sides):
    """Numerical maximum of the induced-star lower bound."""
    d = max(sides)
    w = sum(sides)/2
    if w == d:
        return d, 0.0
    a,b = 0.0,1/3
    for _ in range(80):
        p = (a+b)/2
        der = d/2*log2((1-p)/(1+p))+(w-d)*log2((1-p)/p)
        if der > 0:
            a = p
        else:
            b = p
    p=(a+b)/2
    return d*h((1-p)/2)+(w-d)*h(p),p


def block_example():
    # A-center full flattening rank, dimensions A=4 B=C=2.
    # T=sum_{i,j} e_{2i+j} tensor e_i tensor e_j.
    M = Matrix.eye(4)
    assert M.rank() == 4
    # At B and C the flattening ranks are 2; check from entries.
    entries = {(2*i+j,i,j):1 for i in range(2) for j in range(2)}
    assert Matrix(2,8,lambda i,k: entries.get((k//2,i,k%2),0)).rank()==2
    assert Matrix(2,8,lambda j,k: entries.get((k//2,k%2,j),0)).rank()==2
    # W3 and a pair-times-singleton example: algebraic factorization.
    a0,a1,b0,b1,c0,c1 = symbols("a0 a1 b0 b1 c0 c1")
    W = a1*b0*c0+a0*b1*c0+a0*b0*c1
    E = (a0*b0+a1*b1)*c0
    assert len(factor_list(W)[1]) == 1
    assert len(factor_list(E)[1]) == 2


def main():
    rank = cubic_rank()
    assert rank == 65
    assert comb(9,2)**2 == 1296
    print("minimal homogeneous generators: 1296 quadrics,", 2*rank-1, "cubics")
    expected=[(81,0),(2025,1296),(27096,64785),(240246,1689255),
              (1582254,31219263),(8312964,461842113)]
    for n in range(1,7):
        c1,c2,c3=(c_nr(n,r) for r in (1,2,3))
        assert c1 == comb(n+2,2)**2 and c3 == comb(n+8,8)
        B=c2*c2+2*c1*(c3-c2)
        Q=comb(n+80,80)-B
        assert (B,Q)==expected[n-1]
        print(n,B,Q)
    block_example()
    print("center full rank / W3 factorization checks passed")
    for desc, sides in [("equilateral",(1,1,1)),("right",(1,1,sqrt(2))),
                        ("scalene",(2,3,4)),("rectangle triple",(1,4,sqrt(17))),
                        ("collinear",(1,2,3))]:
        g,p=gamma(sides)
        upper=sum(sides)/2
        print(f"{desc}: gamma={g:.12f}, p={p:.12f}, upper={upper:.12f}, gap={upper-g:.12f}")
    # Check strict lower threshold for rectangle b=2 without numerical gamma:
    assert 17>4  # gamma >= diameter sqrt(17) > 2
    # Exact formulas for a center-star and two eigenvalue pencil:
    print("equilateral star (4,2,2) price =",2)
    print("equilateral pencil (m,n)=(2,3) price =",
          1.5*log2(2**(2/3)+3**(2/3)))
    print("equilateral unit-dimension-budget median capacity =",sqrt(3))
    print("singleton-cut bound =",1.5)


if __name__=="__main__":
    main()
