#!/usr/bin/env python3
"""Exact checks of the rational constants and of the encoding arithmetic of Section 5.1.

It checks the constants k0, s0, the k* window, the derivative bounds and r1 > .425, the exact
split radicands S^2 - 9 D^2 = d, the rational threshold R, and the strict sign for two
instances with two radicals each. It builds no game, no design, no H(t), F(beta) or T, and
does not test the branch reduction.
Standard library only; all arithmetic is in exact integers and Fractions.
Usage: python3 -I -B check_radicals.py
"""
from fractions import Fraction


def F(a, b=1):
    return Fraction(int(a), int(b))


def ck(test, label):
    if not test:
        raise AssertionError(label)


def cmp(x, y):
    return (x > y) - (x < y)


def sq(x):
    return x * x


def isqrt(n):
    # Newton iteration (start 1 << ceil(bits/2))
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


one, two, nine, amin = F(1), F(2), F(9), F(9, 4)
k0, s0 = F(505, 304), F(217, 304)
ratio = k0 / s0
ck(cmp(sq(k0) - amin, sq(s0)) == 0, "split hyperbola")


def kstar2(xi):
    return (amin * sq(ratio)) / (sq(ratio) - sq(xi))


ck(cmp(kstar2(F(998, 1000)), sq(F(165, 100))) > 0, "lower k* window")
ck(cmp(kstar2(F(1002, 1000)), sq(F(167, 100))) < 0, "upper k* window")
ck(cmp(F(424, 100) / (F(4) * F(1268, 1000)), F(835, 1000)) > 0, "lower-end slope .415")
ck(cmp(amin * sq(F(51, 100)) + two * F(51, 100) + sq(F(1, 100)), sq(F(1268, 1000))) < 0,
   "bounded Q at first switch")
ck(cmp(F(1298, 100), sq(F(36, 10))) > 0 and cmp(F(11) / (F(4) * F(36, 10)), F(77, 100)) < 0,
   "H1'(2)>.48")
ck(cmp(F(17), sq(F(5) - two * F(425, 1000))) < 0, "r1>.425")


def radicalBracket(d, Q):
    a = isqrt(d * Q * Q)
    return F(a, Q), F(a + 1, Q)


def instance(ds, K, shouldYes):
    S, XL, XH = F(0), F(0), F(0)
    for d in ds:
        a = radicalBracket(d, 100000)[0]
        da = F(d) / a
        ss = (a + da) / two
        D = (da - a) / F(6)
        u = (ss - D) / two
        v = (ss + D) / two
        ck(cmp(sq(ss) - nine * sq(D), F(d)) == 0, "exact split radicand")
        ck(cmp(u / v, F(99, 100)) >= 0 and cmp(sq(ss), F(d)) >= 0 and
           cmp(sq(ss), F(d) * sq(F(10001, 10000))) <= 0, "near-equal rational shape")
        S = S + ss
        l, h = radicalBracket(d, 10 ** 18)
        XL = XL + l
        XH = XH + h
    ck(cmp(F(K), F(999, 1000) * S) >= 0 and cmp(F(K), F(10001, 10000) * S) <= 0,
       "nontrivial preprocess path")
    B = F(K, 9) * ratio
    p = two * (B - S / nine)
    A = F(5, 4) * p + S / two
    hK = (F(3, 2) * F(K, 9)) / s0
    R = A - F(3, 2) * hK
    ck(cmp(p, F(0)) > 0 and cmp(R, F(0)) > 0, "positive masses")
    ck(cmp(sq(B) - sq(F(K, 9)), sq(hK)) == 0, "encoded rational good threshold")
    # Sign of R-T matches the sign of the difference between these squared radicals.
    dL = sq(B) - sq(XH / nine) - sq(hK)
    dH = sq(B) - sq(XL / nine) - sq(hK)
    ck(cmp(dL, F(0)) > 0 if shouldYes else cmp(dH, F(0)) < 0, "exact encoded strict decision")


M = 1024
K = 2 * M + 1
instance([M * M - 1, (M + 1) * (M + 1) - 1], K, True)
instance([M * M + 1, (M + 1) * (M + 1) + 1], K, False)
print("PASS: derivative/odds window, split norms, rational threshold and strict YES/NO")
