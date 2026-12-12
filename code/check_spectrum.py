"""Exact checks of five small designs of Section 6 (standard library, integer arithmetic).

Three independent reciprocal designs and two correlated two-index designs. For each: the
total-cost identity over all serialized interleavings of one A-type's and one B-type's
crossings, positivity and monotonicity of costs, equal planned bills across tiers, and the
least best response by simultaneous iteration from zero ("iterations" counts its steps).
The final line checks only a divisibility predicate, not a game.
All quantities are integers scaled by 2q; epsilon = 1/(100*2q).
Usage: python3 -I -B check_spectrum.py
"""
from itertools import product


def check_fixture(bits, p, q, L, correlated):
    m = len(bits)
    H = 2 * q
    d = 2 * p
    P = 2
    a = (m + 2) * H
    b = a

    def cost(i, k, l):
        base = a if i == 0 else b
        sgn = d if i == 0 else -d
        return (base + sgn * bits[k - 1]
                + H * (int(l < k) + P * max(k - 1 - l, 0) - max(l - k, 0)))

    # Penalty identity over every interleaving of the 2m serialized crossings.
    checked = 0
    stack = [(0, 0, 0, 0)]
    while stack:
        i, j, s, inv = stack.pop()
        if i == m and j == m:
            if s != m * (a + b + H) + (P - 1) * H * inv:
                raise AssertionError("penalty identity")
            checked += 1
            continue
        if i < m:
            stack.append((i + 1, j, s + cost(0, i + 1, j), inv + max(i - j, 0)))
        if j < m:
            stack.append((i, j + 1, s + cost(1, j + 1, i), inv + max(j - i, 0)))

    # Positivity and monotonicity of costs.
    for i in range(2):
        for k in range(1, m + 1):
            for l in range(m + 1):
                c = cost(i, k, l)
                if c < 0 or (l < m and c < cost(i, k, l + 1)) or (k < m and c > cost(i, k + 1, l)):
                    raise AssertionError("monotonicity")

    def mass(x, y):
        if correlated:
            return p if x == y else q - p
        return 1

    def wins(i, k, x, y):
        if i == 0:
            return x <= y if bits[k - 1] == 0 else x < y
        return x < y if bits[k - 1] == 0 else x <= y

    def own(i, x, y):
        return mass(x, y) if i == 0 else mass(y, x)

    def planned(i, k, x):
        return sum(own(i, x, y) * cost(i, k, k - 1 + int(not wins(i, k, x, y))) for y in range(L))

    G = [a + (H + d) // 2, b + (H - d) // 2]
    W = sum(mass(x, y) for x in range(L) for y in range(L))
    R = [[0] * L, [0] * L]
    for i in range(2):
        tot = 0
        for x in range(L):
            v = planned(i, 1, x)
            R[i][x] = v
            tot += v
            for k in range(1, m + 1):
                if planned(i, k, x) != v:
                    raise AssertionError("same-type funding")
        if tot != W * G[i]:
            raise AssertionError("reserve")

    # Least best response by simultaneous iteration from all zero.
    actions = [[0] * L, [0] * L]
    iterations = 0
    while True:
        nxt = []
        for i in range(2):
            row = []
            for x in range(L):
                ret = 0
                for k in range(1, m + 1):
                    bill = sum(own(i, x, y) * cost(i, k, l) for y, l in enumerate(actions[1 - i]))
                    if R[i][x] * (100 * G[i] + 1) > 100 * G[i] * bill:
                        ret += 1
                    else:
                        break
                row.append(ret)
            nxt.append(row)
        iterations += 1
        if nxt == actions:
            break
        actions = nxt
        if iterations > 2 * m * L + 1:
            raise AssertionError("iteration")
    if not all(v == m for row in actions for v in row):
        raise AssertionError("least target")
    return m, p, q, L, correlated, checked, iterations


def as_json(r):
    m, p, q, L, c, checked, iterations = r
    return ('{"m":%d,"p":%d,"q":%d,"L":%d,"correlated":%s,"checked":%d,"iterations":%d}'
            % (m, p, q, L, "true" if c else "false", checked, iterations))


fixtures = [([0, 1], 1, 2, 2, False), ([1, 0, 1, 0, 1], 1, 7, 7, False),
            ([0, 1, 0, 1, 0, 1, 1], 1, 3, 3, False), ([0, 1, 0, 1, 1], 2, 5, 2, True),
            ([0, 1, 1, 0], 4, 7, 2, True)]
for fx in fixtures:
    print(as_json(check_fixture(*fx)))


def binding_spectrum(numerators, q):
    vals = sorted(set(numerators))
    return len(vals) == 1 or (len(vals) == 2 and q % (vals[1] - vals[0]) == 0)


if (binding_spectrum([0, 2], 5) or binding_spectrum([0, 4], 7)
        or binding_spectrum([0, 1, 2], 6) or not binding_spectrum([0, 1, 0], 7)):
    raise AssertionError("spectrum controls")
print("spectrum predicate controls PASS (arithmetic only: 2/5, 4/7 and three levels not in the predicate)")
