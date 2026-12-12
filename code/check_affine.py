"""Exact checks of the four-player item table, a directed four-cycle and three-player
comparison boundaries (Section 2).

Usage: python3 -I -B check_affine.py
"""
from fractions import Fraction as F
from itertools import permutations
from math import prod

M = [F(1), F(13,2), F(9,2), F(2)]
D = [[0,1,1,2], [3,0,1,3], [3,2,0,1], [1,1,3,0]]
N = range(4)
P, Q = (0,2,3,1), (3,0,1,2)
orders = list(permutations(N))

def costs(order, diagonal, discounts):
    cv = [0]*len(order)
    early = []
    for i in order:
        cv[i] = diagonal[i] - sum(discounts[i][j] for j in early)
        early.append(i)
    return tuple(cv)

C = {o:costs(o, [10+x for x in M], D) for o in orders}
assert [o for o in orders if sum(C[o]) == 40] == [P,Q]
assert min(sum(C[o]) for o in orders if o not in (P,Q)) == 41
assert C[P] == (11,F(19,2),F(23,2),8)
assert tuple((a+b)/2 for a,b in zip(C[P],C[Q])) == (10,)*4
assert max(max(v[i] for v in C.values())-min(v[i] for v in C.values()) for i in N) == 7
for blocked in N:
    assert tuple(i for i in P if i != blocked) != tuple(i for i in Q if i != blocked)
print("Four-player affine item: two modal orders, totals 40, next 41; hybrid rigidity PASS")

# A directed four-cycle with one actor (index 4) outside the cycle, priced at zero, that both
# helps a cycle actor and is helped by one.
u, v = list(map(F,(3,4,2,5))), list(map(F,(1,0,1,2)))
r, b = F(1), F(0)
for i in N:
    r, b = r*v[i]/u[i], (b*v[i]+1)/u[i]
prices = [b/(1-r)]
for i in range(3):
    prices.append((v[i]*prices[i]+1)/u[i])
assert all(x>0 for x in prices)
assert all(prices[(i+1)%4]*u[i]-prices[i]*v[i]==1 for i in N)
assert prod(u)-prod(v)>0
g = [[F(0) for _ in range(5)] for _ in range(5)]
for i in N:
    g[(i+1)%4][i] = u[i]
    g[i][(i+1)%4] = v[i]
g[0][4] = 6
g[4][1] = 7
base = [10+sum(row) for row in g]
total = {}
for o in permutations(range(5)):
    cv = costs(o,base,g)
    total[o] = sum(prices[i]*cv[i] for i in N)
opt = min(total.values())
good = [o for o in total if total[o]==opt]
rotations = {tuple((i+k)%4 for i in N) for k in N}
assert {tuple(i for i in o if i!=4) for o in good} == rotations
assert all(o.index(4)<o.index(0) for o in good)
assert {tuple(i for i in o if i not in (3,4)) for o in good} == {(0,1,2),(1,2,0),(2,0,1)}
print("Directed graph: zero reverse edge, equal positive cycle prices, core rotations PASS")

# Three-player upper face. Exact perimeter and centroid tests in barycentric coordinates.
s = F(3,4)
center = (F(2,3),)*3
assert max(center)<s
allowed = {(1,1,0),(1,0,1),(0,1,1)}
for x in allowed:
    assert min(x[i]+x[(i+1)%3]*x[(i+2)%3] for i in range(3))<=1
assert min(center[i]+center[(i+1)%3]*center[(i+2)%3] for i in range(3))>1
y = tuple(F(a+b,2) for a,b in zip((1,1,0),(1,0,1)))
assert min(y[i]+y[(i+1)%3]*y[(i+2)%3] for i in range(3))==1
print("Three-player comparisons: face boundary test and dominant-state centroid gap PASS")
