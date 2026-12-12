"""Check the uniform-prior rational calibration of Section 2 against exact game tables.

Usage: python3 -I -B check_calibration.py
"""
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd, lcm

F, R = (0, 1, 2), (2, 1, 0)
orders = tuple(permutations(range(3)))
moves = {(order[i], frozenset(order[:i])) for order in (F, R) for i in range(3)}

def exgcd(a, b):
    if not b:
        return (a, 1, 0)
    d, x, y = exgcd(b, a % b)
    return d, y, x - (a // b) * y

def bezout_parts(qs):
    L = lcm(*qs)
    coeffs, g = [], 0
    for q in qs:
        g, u, v = exgcd(g, L // q)
        coeffs = [u * x for x in coeffs] + [v]
    assert g == 1
    bs = [x % q for x, q in zip(coeffs, qs)]
    b0 = Q(1, L) - sum(Q(b, q) for b, q in zip(bs, qs))
    assert b0.denominator == 1 and abs(b0) <= len(qs)
    return L, int(b0), bs

def item(i, S):
    return 10 - 2 * len(S) + ((i, frozenset(S)) not in moves)

def cal(c, i, S):
    return c + 2 * i - sum(2 if j < i else 1 for j in S)

def order_cost(fn, order):
    v = [0, 0, 0]
    for i, actor in enumerate(order):
        v[actor] = fn(actor, order[:i])
    return tuple(v)

def check_case(a, correct):
    m, A = len(a), sum(a)
    qs = [x.denominator for x in a]
    L, b0, bs = bezout_parts(qs)
    eta = Q(1, 1000 * L)
    M = max(x.numerator for x in a) * 8 + 6
    cs = [M - 8 * w - Q(b, 1000 * q) for w, b, q in zip(a, bs, qs)]
    rg = m * M + Q(b0, 1000)
    assert rg - sum(cs) == 8 * A + eta
    assert 136 * eta < Q(2, L)
    assert rg > 0 and all(c > 0 for c in cs)
    for i in range(3):
        rivals = tuple(j for j in range(3) if j != i)
        for fn in [item] + [lambda i, S, c=c: cal(c, i, S) for c in cs]:
            for active in ((), (rivals[0],), (rivals[1],), rivals):
                assert fn(i, active) > 0
                for j in set(rivals) - set(active):
                    assert fn(i, active + (j,)) < fn(i, active)
    cf, cr = order_cost(item, F), order_cost(item, R)
    assert cf == (10, 8, 6) and cr == (6, 8, 10)
    assert all(sum(order_cost(item, o)) >= 25 for o in orders if o not in (F,R))
    for c in cs:
        fn = lambda i, S: cal(c, i, S)
        assert order_cost(fn, F) == (c, c, c)
        for o in orders:
            v = order_cost(fn, o)
            assert max(abs(x-c) for x in v) <= 4
            assert sum(v) == 3*c + sum(o[i] > o[j] for i in range(3) for j in range(i+1,3))
    gaps = []
    for sign in product((1, -1), repeat=m):
        delta = sum(s*x for s,x in zip(sign,a))
        vf = [sum(x*order_cost(item,F if s==1 else R)[i] for s,x in zip(sign,a)) for i in range(3)]
        assert vf == [8*A+2*delta,8*A,8*A-2*delta]
        if delta:
            assert abs(delta) >= Q(1,L)
        gaps.append(abs(delta))
    assert (min(gaps) == 0) == correct
    # Build the conditional product-mixture witness, including exact reserve masses.
    for kp in [2] + ([1] if correct else []):
        rows = [[], [], []]
        if kp == 1:
            good_sign = next(sign for sign in product((1,-1),repeat=m) if sum(s*x for s,x in zip(sign,a))==0)
        for t,w in enumerate(a):
            mix = [(F,Q(1,2)),(R,Q(1,2))] if kp == 2 else [(F if good_sign[t]==1 else R,Q(1))]
            for o,p in mix:
                for i,v in enumerate(order_cost(item,o)):
                    rows[i].append(w*p*v)
            for i in range(3):
                rows[i].append(cs[t])
        for row in rows:
            assert sum(row) == rg - eta
            probs = [(r + eta/(2*len(row)))/rg for r in row]
            assert sum(probs) < 1 and all(p > 0 for p in probs)
    print("weights", ",".join(map(str,a)), "L", L, "partition", correct, "exact budget slack", eta)

check_case([Q(1,3),Q(1,5),Q(1,3),Q(1,5)], True)
check_case([Q(1,3),Q(1,5),Q(1,7)], False)
check_case([Q(1,2),Q(1,3),Q(1,6)], True)
check_case([Q(1,11),Q(1,13),Q(1,17),Q(1,19),Q(1,23),Q(1,29)], False)
print("Uniform rational calibration, strict complements, and exact reserve witness: PASS")
