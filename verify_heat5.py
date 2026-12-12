#!/usr/bin/env python3
"""Exact small-matrix certificates for I I'' >= theta (I')^2, d=3,4,5.
Run   python3 verify_heat5.py   using only the Python standard library.

Each coefficient row is rational.  A completed square is checked by Sylvester's
criterion.  The differential identities and the link between these matrices
and the integrated inequality are proved in the accompanying manuscript.
"""
from fractions import Fraction as Q
from itertools import permutations

# d : theta numerator in thousandths, denominator, (a,c,g,k,l,m,lambda)*den.
DATA = {
    3: (712, 100000, (-95078,-38910,22817,37942,7030,12742,33240)),
    4: (467, 100000, (-92746,-34896,27126,35398,5567,12735,33797)),
    5: (145, 1000000, (-900788,-300940,324425,320284,38054,127413,344341)),
}


def determinant(matrix, n):
    """Leibniz formula for the leading n by n principal minor, n<=5."""
    total = Q(0)
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i+1,n))
        term = Q((-1)**inv)
        for i in range(n):
            term *= matrix[i][p[i]]
        total += term
    return total


def blocks(d):
    numer, denom, row = DATA[d]
    theta = Q(numer, 1000)
    a,c,g,k,l,m,lam = (Q(x,denom) for x in row)
    n = d-1
    A,B,C,D,E = 1+a, -a, 2+a+2*c, 2-a-c, -c
    F,G = c+k, -c+g+l
    P,R,S = 2+2*g+2*k, g, l
    L,U,V,W = k+2*l, g+k+4*m, l+m, m
    scalar = [
        [A+B, B, (C+D+E)/2, E/2, (F+G)/2],
        [B, 3*A/n+B, (D+E)/2, (C/n+E)/2, G/2],
        [(C+D+E)/2, (D+E)/2, P+L+R+S, (L+2*S)/2, (U+V)/2],
        [E/2, (C/n+E)/2, (L+2*S)/2, R/n+S, V/2],
        [(F+G)/2, G/2, (U+V)/2, V/2, W],
    ]
    b = [1,1,1+3*lam,lam,lam]
    residual = [[scalar[i][j] - theta*b[i]*b[j] for j in range(5)]
                for i in range(5)]
    vector = [[3*A+B, B, (2*C+D)/2],
              [B, 3*A/(n+2)+B, D/2],
              [(2*C+D)/2, D/2, P+2*R]]
    transverse = [[3*A, C/2], [C/2, R]]
    if A <= 0:
        raise ArithmeticError('uncontrolled tensor component')
    return theta, (residual, vector, transverse)


def main():
    for d in DATA:
        theta, matrices = blocks(d)
        mins = []
        for M in matrices:
            if M != [list(row) for row in zip(*M)]:
                raise ArithmeticError("matrix is not symmetric")
            vals = [determinant(M, j) for j in range(1,len(M)+1)]
            if min(vals) <= 0:
                raise ArithmeticError("nonpositive leading minor")
            mins.append(min(vals))
        print("d =", d, " theta =", theta)
        print("Minimum leading principal minor in each of the three blocks")
        print("  ", ", ".join(str(x) for x in mins))
    print("All 30 leading principal minors are strictly positive.")


if __name__ == "__main__":
    main()
