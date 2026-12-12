"""Exact checks for Section 2 (Theorem 2): a two-player witness, the base item table,
the combinatorial step of the hybrid argument, and integer PARTITION fixtures.

The hybrid check enumerates the twenty pairs of rank triples with six distinct ranks, one
in order 123 and one in order 321, and checks that a single coordinate replacement cannot
switch between the two orders. It does not check the inequality alpha*beta <= 2*delta or
the rounding bound 9*delta. The PARTITION fixtures use an earlier integer normalization
(item states with prior proportional to the weights, slack 1/(1000A)), not the uniform-prior
rational calibration of the text, which check_calibration.py checks. The labels K=1 / K=2
are read off the subset-sum decision, not computed from a product design.
Standard library only; exact rational arithmetic (fractions.Fraction).
Usage: python3 -I -B check_orders.py
"""
from fractions import Fraction as Q
from itertools import permutations


def check(v, msg):
    if not v:
        raise AssertionError(msg)


F, R = [0, 1, 2], [2, 1, 0]
names = lambda o: "".join(str(i + 1) for i in o)
pop = lambda x: sum(1 for i in range(3) if x & (1 << i))

edge = set()
for o in (F, R):
    S = 0
    for i in o:
        edge.add((S, i))
        S |= 1 << i


def d(i, S):
    return 10 - 2 * pop(S) + (0 if (S, i) in edge else 1)


def costs(o):
    out = [None] * 3
    S = 0
    for i in o:
        out[i] = d(i, S)
        S |= 1 << i
    return out


for i in F:
    for S in range(8):
        if not (S & (1 << i)):
            check(6 <= d(i, S) <= 11, "cost range")
            for j in F:
                if i != j and not (S & (1 << j)):
                    check(d(i, S) - d(i, S | (1 << j)) >= 1, "strict complements")

perms3 = [list(p) for p in permutations(F)]  # lexicographic enumeration
for o in perms3:
    total = sum(costs(o))
    check(total >= 24, "chain cost lower")
    check((total == 24) == any(names(p) == names(o) for p in (F, R)), "unique zero-penalty orders")


def order(u):
    # indices sorted by value, ties by index
    return sorted(range(len(u)), key=lambda i: (u[i], i))


hybrids = 0
for p in permutations([1, 2, 3, 4, 5, 6]):
    u, v = list(p[:3]), list(p[3:])
    if names(order(u)) != "123" or names(order(v)) != "321":
        continue
    check(any(names(order(v[:k] + u[k:])) not in ("123", "321") for k in (1, 2)), "hybrid rigidity")
    hybrids += 1


def test(items, expected):
    A = sum(items)
    eps = Q(1, 1000 * A)
    g = Q(8) + eps
    u = [Q(w, A) for w in items]
    chosen = None
    for mask in range(2 ** len(items)):
        W = sum(((mask >> i) & 1) * w for i, w in enumerate(items))
        if 2 * W == A:
            chosen = mask
        else:
            excess = Q(2 * abs(2 * W - A), A)
            check(not (excess < Q(2, A)) and 136 * eps < excess, "rounding gap")
    check((chosen is not None) == expected, "partition decision")

    def checkFunding(paths):
        for i in F:
            nominal = sum((u[t] * p * costs(o)[i] for t, o, p in paths), Q(0))
            check(nominal == 8, "cost-eight target")
            reserve = sum((u[t] * p * (costs(o)[i] + eps / 2) / g for t, o, p in paths), Q(0))
            check(reserve < 1, "strict G reserve")
            for t, o, p in paths:
                zi = Q(1, 2) * u[t] * p
                gi = zi * (costs(o)[i] + eps / 2)
                check(zi * costs(o)[i] < gi, "strict per label")

    checkFunding([x for t in range(len(items)) for x in ((t, F, Q(1, 2)), (t, R, Q(1, 2)))])
    if expected:
        checkFunding([(t, F if (chosen >> t) & 1 else R, Q(1)) for t in range(len(items))])
    return "[" + ",".join(map(str, items)) + "] K=" + ("1" if expected else "2")


def twoPlayerLP():
    planned = [[Q(1, 2), Q(3), Q(1)], [Q(1, 2), Q(1), Q(3)]]
    for i in range(2):
        c = sum(r[0] * r[1 + i] for r in planned)
        check(c == 2 and c < Q(9, 4), "LP reserve slack")
    g = Q(9, 4)
    check(Q(1, 2) * (3 + Q(1, 8)) / g + Q(1, 2) * (1 + Q(1, 8)) / g < 1, "A split label funding")
    check((2 + Q(1, 8)) / g < 1, "B middle label funding")
    return "2-player LP: forward=reverse=1/2, costs=(2,2), budget=(9/4,9/4)"


out = "\n".join([
    twoPlayerLP(),
    "Distinct forward/reverse hybrid pairs verified: " + str(hybrids),
    test([1, 1], True), test([1, 2], False), test([2, 3, 4, 5], True), test([2, 2, 2], False),
    test([3, 7, 8, 12], True), test([2, 4, 8, 16], False),
    "Exact costs, hybrid order check and funding: PASS",
])
print(out)
