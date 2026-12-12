"""Exact numbers of the example of Section 3.5 (a pair constraint that cannot be dropped).

Computes the cuts and pooled low inequalities of the weak target and of the targets with
y2 changed by +1/1000 and -1/1000, and peels the weak target and the strict target (in the
game with favorable gains scaled by 999/1000) backward. The peel uses a simpler rule than
the recursion of the text (it moves a player of a first minimal tight set) and does no
forward incentive check. Standard library only; exact rational arithmetic.
Usage: python3 -I -B check_pair_cut.py
"""
import json
from fractions import Fraction as Q

ONE, ZERO = Q(1), Q(0)


def qs(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def U(v):
    a, b, c = v
    return a + 2*b + 3*c + Q(1, 2)*a*b + Q(1, 4)*a*c + Q(3, 4)*b*c + Q(1, 16)*a*b*c


def W(v):
    a, b, c = v
    return 3*a + 4*b + 5*c - Q(1, 4)*a*b - Q(1, 2)*a*c - Q(3, 4)*b*c + Q(1, 8)*a*b*c


def omit(v, M):
    return [ZERO if (M >> i) & 1 else a for i, a in enumerate(v)]


def d(H, v, i):
    return H([ONE if i == j else a for j, a in enumerate(v)]) - H(omit(v, 1 << i))


def cut(r, x, y, M):
    return r*(U(x) - U(omit(x, M))) - (W(y) - W(omit(y, M)))


x0 = [Q(1, 4)]*3
y0 = [Q(1, 10), ZERO, Q(1, 16)]
y0[1] = cut(ONE, x0, y0, 3) / d(W, y0, 1)


def low(r, x, y, i):
    return r*(1 - x[i])*d(U, x, i) - (1 - y[i])*d(W, y, i)


def checks(r, x, y):
    return {"y": [qs(v) for v in y],
            "F": [qs(cut(r, x, y, M)) for M in range(1, 8)],
            "low": [qs(low(r, x, y, i)) for i in range(3)]}


def step(r, x, y, i):
    k = r*d(U, x, i)/d(W, y, i)
    t, why = y[i]/k, 0
    for M in range(1, 8):
        if not (M >> i) & 1:
            b = k*d(W, omit(y, M), i) - r*d(U, omit(x, M), i)
            if b > 0:
                tM = cut(r, x, y, M)/b
                if tM < t:
                    t, why = tM, M
    if not t > 0:
        raise RuntimeError("no positive stage")
    x = x[:]; y = y[:]
    x[i] -= t; y[i] -= k*t
    return x, y, {"i": i + 1, "dx": qs(t), "dy": qs(k*t), "why": why}


def run(r, ybase):
    x, y, out = x0[:], ybase[:], []
    while any(v > 0 for v in y):
        tight = [M for M in range(1, 8)
                 if cut(r, x, y, M) == 0 and any((M >> i) & 1 and y[i] > 0 for i in range(3))]
        tight = [M for M in tight if not any(N != M and (M & N) == N for N in tight)]
        i = next(i for i in range(3) if y[i] > 0 and (not tight or (tight[0] >> i) & 1))
        x, y, rec = step(r, x, y, i)
        out.append(rec)
        if len(out) > 7:
            raise RuntimeError("too many stages")
        for M in range(1, 8):
            if cut(r, x, y, M) < 0:
                raise RuntimeError("negative cut")
    return {"out": out, "remainder": [qs(v) for v in x]}


def changed(k):
    return [y0[0], y0[1] + Q(k, 1000), y0[2]]


result = {"weak": checks(ONE, x0, y0),
          "reject": checks(ONE, x0, changed(1)),
          "strict": checks(ONE, x0, changed(-1)),
          "weakPath": run(ONE, y0),
          "strictPathHardened": run(Q(999, 1000), changed(-1))}
print(json.dumps(result, indent=2))
