#!/usr/bin/env python3
"""Exact certificate for negative Fisher curvature in dimension 41.
Run   python3 verify_heat41.py   (standard library, no floating point).
The two computations use the log-Hessian identity and the differentiated
entropy identity, respectively.  The transfer to R^41 is proved in the paper.
This script verifies the four polynomial integrals, not the analytic lemmas.
"""
from fractions import Fraction as Q
from math import comb
from itertools import zip_longest


class Poly(tuple):
    """Rational polynomial, lowest coefficient first."""
    def __new__(cls, coefficients):
        if isinstance(coefficients, (int, Q)):
            coefficients = [coefficients]
        z = [Q(c) for c in coefficients]
        while len(z) > 1 and z[-1] == 0:
            z.pop()
        return super().__new__(cls, z or [Q(0)])

    def __add__(self, other):
        return Poly(a+b for a,b in zip_longest(self, Poly(other), fillvalue=0))

    __radd__ = __add__

    def __neg__(self):
        return Poly(-v for v in self)

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        other = Poly(other)
        z = [Q(0)] * (len(self)+len(other)-1)
        for i, a in enumerate(self):
            if a:
                for j, b in enumerate(other):
                    z[i+j] += a*b
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative power")
        out, base = Poly(1), self
        while n:
            if n % 2:
                out = out * base
            n //= 2
            if n:
                base = base * base
        return out

    def diff(self):
        return Poly(i*self[i] for i in range(1, len(self)))

    def at(self, x):
        total = Q(0)
        for c in reversed(self):
            total = x*total + c
        return total

    def integral(self, a, b):
        return sum(c*(b**i-a**i)/i for i,c in enumerate(self, 1))


# Columns r, H, H', H''.  Each decimal below is an exact rational.
DATA = """0     70     0      -1120
0.90   1.975  -17.84  140
0.96   1.193  -7.51   198
1.01   1.0147 -0.96   52
1.08   1      0       0"""
KNOTS = [tuple(map(Q, s.split())) for s in DATA.splitlines()]
r = Poly([0, 1])


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def segment(left, right):
    a, h, s, v = left
    b, k, t, w = right
    l = b-a
    control = [h, h+l*s/5, h+2*l*s/5+l*l*v/20,
               k-2*l*t/5+l*l*w/20, k-l*t/5, k]
    require(min(control) >= 1 and max(control) <= 70, "positivity bound")
    u = (r-a) * (1/l)
    H = sum(comb(5,i)*c*u**i*(1-u)**(5-i) for i,c in enumerate(control))
    for x, *values in [left, right]:
        p = H
        for value in values:
            require(p.at(x) == value, "Hermite endpoint mismatch")
            p = p.diff()
    return H


def log_hessian(H):
    # r^40 H^6 (||third log derivatives||^2 - 2 tr(log Hessian)^3) / 36
    s = H.diff()
    t = s.diff()
    v = t.diff()
    A = H**2*v - 3*H*s*t + 2*s**3
    B = H*t - s**2
    C = r*H*B - H**2*s
    return (r**40*(A**2 - 12*B**3) + 120*r**36*C**2
            - 480*r**37*(H*s)**3)


def entropy_route(H):
    # Twice the third entropy derivative divided by 36, after integration
    # by parts. The two integrands need only agree after summing intervals.
    s = H.diff()
    L = r*s.diff() + 40*s
    B = H*L + 5*r*s**2
    C = 4*H*L + 14*r*s**2
    u = H*(r*B.diff()-B) + 4*r*s*B
    v = H*(r*C.diff()-C) - 2*r*s*C
    return Q(1,4)*r**36*(u*v+6*r*B**3)


def main():
    total, other = Q(0), Q(0)
    for i, (left, right) in enumerate(zip(KNOTS, KNOTS[1:]), 1):
        a, b = left[0], right[0]
        H = segment(left, right)
        g = log_hessian(H)
        require(len(g)-1 <= 64, "degree bound")
        j = g.integral(a, b)
        total += j
        other += entropy_route(H).integral(a, b)
        lo = (j*1000)//1
        print("J%d in [%d/1000, %d/1000]" % (i, lo, lo+1))
    require(total == other, "independent integral mismatch")
    require(-1812 < total < -1811, "unexpected sign or magnitude")
    print("Exact J =", total)
    print("Both rational integrals agree.  -1812 < J < -1811 < 0.")


if __name__ == "__main__":
    main()
