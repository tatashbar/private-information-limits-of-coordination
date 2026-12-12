"""Exact checks of the finite facts behind the lower bound of Theorem 9 (Section 4).

Block tables, minima and fibers, the guard (insertion) facts, the 10x10 determinant and the
rational interior point for the 11-actor fixture (one copy of A and B, no copy of C), and the
representation of the sizes 17..2000. The reserve cushion: only its denominator is computed;
the inequalities that make the choice of eta work are proved in the text, not tested here.
Larger n follow from the gluing argument of the text and are not tested.
All arithmetic is on Python integers (exact). Usage: python3 -I -B check_guards.py
"""
from itertools import permutations

CA = [[1,2,0],[1,3,-1106],[1,4,-935],[1,5,5034],[1,6,3716],[1,7,-6580],[2,3,-4021],[2,4,-3007],[2,5,-2331],[2,6,3773],[2,7,247],[3,4,-1160],[3,5,-3929],[3,6,2513],[3,7,1892],[4,5,3921],[4,6,-2377],[4,7,-5328],[5,6,-4844],[5,7,7410],[6,7,2781]]
CB = [[1,3,210],[1,4,-327],[1,6,813],[1,7,-1682],[2,3,-839],[2,4,-1535],[2,6,542],[2,7,567],[3,4,-442],[3,5,-817],[3,6,912],[3,7,714],[4,5,1303],[4,6,-422],[4,7,-1798],[5,6,-1359],[5,7,1870],[6,7,486],[2,5,-542],[1,2,-95],[1,5,1082]]
CC = [[1,2,3],[1,3,-4],[1,4,0],[1,5,-4],[1,6,0],[2,3,4],[2,4,-2],[2,5,-3],[2,6,3],[3,4,4],[3,5,-4],[3,6,1],[4,5,3],[4,6,-26],[5,6,-3]]


def check(b, m):
    if not b:
        raise SystemExit("FAIL: " + m)


def discounts(n, C):
    b = [[0] * n for _ in range(n)]
    for i, j, w in C:
        if w > 0:
            b[j - 1][i - 1] = w
        elif w < 0:
            b[i - 1][j - 1] = -w
    return b


def chart(n, C):
    b = discounts(n, C)
    a = [sum(r) for r in b]
    out, m = [], None
    for p in permutations(range(1, n + 1)):          # lexicographic order
        d = a[:]
        for i in range(n):
            for j in range(i):
                d[p[i] - 1] -= b[p[i] - 1][p[j] - 1]
        s = sum(d)
        if m is None or s < m:
            m, out = s, []
        if s == m:
            out.append({"o": "".join(map(str, p)), "d": d})
    return {"out": out, "m": m, "a": a}


def bare(A):
    """Fraction-free Bareiss determinant."""
    A = [r[:] for r in A]
    sign, p = 1, 1
    n = len(A)
    for k in range(n - 1):
        j = k
        while j < n and A[j][k] == 0:
            j += 1
        if j == n:
            return 0
        if j != k:
            A[j], A[k] = A[k], A[j]
            sign = -sign
        for i in range(k + 1, n):
            for jj in range(k + 1, n):
                num = A[i][jj] * A[k][k] - A[i][k] * A[k][jj]
                check(num % p == 0, "Bareiss division")
                A[i][jj] = num // p
        p = A[k][k]
    return sign * A[-1][-1]


def key(o, H):
    return "".join(c for c in o if c in H)


def fib(F, H, h):
    return [r for r in F["out"] if key(r["o"], H) == h]


def apart(u, v):
    return all(u["o"].replace(k, "", 1) != v["o"].replace(k, "", 1) for k in u["o"])


def iso(L):
    return all(i == j or apart(u, v) for i, u in enumerate(L) for j, v in enumerate(L))


A, B, C = chart(7, CA), chart(7, CB), chart(6, CC)
Oa, Ob, Oc = fib(A, "125", "152"), fib(B, "125", "152"), fib(C, "146", "641")
a1, a2 = fib(A, "125", "125"), fib(A, "125", "215")
b1, b2 = fib(B, "125", "125"), fib(B, "125", "215")
c1, c2 = fib(C, "146", "614"), fib(C, "146", "164")
check(A["m"] == 20235 and B["m"] == 5356 and C["m"] == 11, "minima")
check(len(A["out"]) == 7 and len(B["out"]) == 7 and len(C["out"]) == 7, "complete optimum counts")
check(",".join(str(len(x)) for x in [Oa, Ob, Oc, a1, a2, b1, b2, c1, c2]) == "5,5,4,1,1,1,1,2,1", "fiber counts")
for L in [Oa, Ob, Oc, c1]:
    check(iso(L), "within-fiber isolation")
check(all(apart(u, v) for u in Oa for v in a1 + a2), "A blocks old vs new transitions")
check(apart(b1[0], b2[0]), "B blocks new vs new transition")
private7, anchor = [2, 3, 5, 6], [0, 1, 4]


def row(a, b):
    return [a["d"][i] for i in private7] + [b["d"][i] for i in private7] + [a["d"][i] + b["d"][i] for i in anchor]


rows = [row(Oa[0], Ob[0])] + [row(a, Ob[0]) for a in Oa[1:]] + [row(Oa[0], b) for b in Ob[1:]] + [row(a1[0], b1[0]), row(a2[0], b2[0])]
vv = [[x for j, x in enumerate(r) if j != 8] for r in rows]
D = [[x - vv[0][j] for j, x in enumerate(r)] for r in vv[1:]]
minor = bare(D)
check(minor == -1626336796461784796633310747638568, "glued full dimension")
check(bare([[r["d"][i] - Oc[0]["d"][i] for i in [1, 2, 4]] for r in Oc[1:]]) == -120, "C private minor")


def sem(n):
    for a in range(n + 1):
        if n >= 11 + 3 * a and (n - 11 - 3 * a) % 4 == 0:
            return True
    return False


for n in range(17, 2001):
    check(sem(n), "semigroup")
d = 10
Bbound = max(A["a"]) + max(B["a"])
M = 1
for i in range(1, d + 1):
    M *= i
M *= (Bbound + 1) ** d                       # M = d! (B_0+1)^d, as in Section 4
Q = 1000 + 100 * (d + 1) * M
qd = Q ** d
den = (d + 1) * qd
target = [qd * sum(r[j] for r in vv) + (d + 1) * Q ** (d - j - 1) for j in range(len(vv[0]))]
rhs = [x - vv[0][j] * den for j, x in enumerate(target)]
Dt = [[D[k][j] for k in range(len(D))] for j in range(len(D[0]))]
bar = [bare([[rhs[k] if j == i else x for j, x in enumerate(r)] for k, r in enumerate(Dt)]) for i in range(len(Dt))]
orient = -1 if minor < 0 else 1
check(all(x * orient > 0 for x in bar), "moment point inside simplex positive")
check(sum(x * orient for x in bar) < minor * orient * den, "base barycentric weight positive")
check(Q > (d + 1) * M, "rational-root separation denominator")
R, N = 49, 11
epDen = 10 * (Bbound + 1) * N * N * R * R * (d + 1) * d * M * qd
check(epDen > 0, "cushion denominator")
print("Exact block minima A/B/C: " + "/".join(str(x) for x in [A["m"], B["m"], C["m"]]))
print("Old/new fibers A 5/1/1, B 5/1/1, C 4/2/1 and cross guards: PASS")
print("Two-block full dimension determinant: " + str(minor))
print("Moment target simplex: PASS; reserve cushion denominator computed")
print("Semigroup actor counts 17 through 2000: PASS")


def by_subset_dp(n, C):
    b = discounts(n, C)
    a = [sum(r) for r in b]
    full = (1 << n) - 1
    m = [None] * (full + 1)
    lists = [[] for _ in range(full + 1)]
    m[0], lists[0] = 0, [""]
    for S in range(1, full + 1):
        for i in range(n):
            if (S >> i) & 1:
                T = S ^ (1 << i)
                v = m[T] + sum(b[i][j] for j in range(n) if (T >> j) & 1)
                if m[S] is None or v > m[S]:
                    m[S], lists[S] = v, []
                if v == m[S]:
                    lists[S].extend(x + str(i + 1) for x in lists[T])
    return sum(a) - m[full], sorted(lists[full])


for n, C0, F0 in [(7, CA, A), (7, CB, B), (6, CC, C)]:
    mn, orders = by_subset_dp(n, C0)
    check(mn == F0["m"] and orders == sorted(r["o"] for r in F0["out"]), "independent subset DP")
print("Exhaustive permutation enumeration independently matched by subset DP: PASS")
