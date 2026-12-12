"""Exact adverse band and favorable funding for >=3 distinct offsets (Section 6.5).

Builds the correlated J, J+D design and checks every planned same-label funding
inequality against the layered schedule. It does not iterate best responses and does not
test the lower bound of Theorem 15. It asserts that every atom of D is positive, so it does
not cover offsets whose spread is exactly one.
Usage: python3 -I -B check_many_offsets.py
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import ceil

def run(beta, eps):
    beta=tuple(map(Q,beta))
    m=len(beta)
    a=b=Q(m+2)
    levels=sorted(set(beta))
    assert len(levels)>=3
    low,delta=levels[0],levels[-1]-levels[0]
    gA=a+low+(1+delta)/2
    gB=b-low+(1-delta)/2
    q=[(1+delta)/2-(x-low) for x in levels]
    law=[1-q[0]]+[q[i-1]-q[i] for i in range(1,len(q))]+[q[-1]]
    assert all(p>0 for p in law) and sum(law)==1
    assert all(sum(law[i+1:])==q[i] for i in range(len(levels)))
    H=1+ceil(Q(2*len(levels),1)/eps)
    arms=[defaultdict(lambda: [Q(0) for _ in range(m)]),defaultdict(lambda:[Q(0) for _ in range(m)])]
    mass=[defaultdict(Q),defaultdict(Q)]
    for j in range(1,H+1):
        for d,p in enumerate(law):
            w=p/H
            mass[0][j]+=w
            mass[1][j+d]+=w
            for k,offset in enumerate(beta):
                U=int(d>levels.index(offset)) # A rank j+index+1/2 precedes B rank j+d.
                arms[0][j][k]+=w*(a+offset+U)
                arms[1][j+d][k]+=w*(b-offset+1-U)
    assert all(sum(side.values())==1 for side in mass)
    for t,side in enumerate(arms):
        gt=(gA,gB)[t]
        max_debit=sum(max(row) for row in side.values())
        if t==0:
            assert max_debit==gt
        else:
            for label in range(1+len(levels),H+1):
                assert all(val==mass[t][label]*gt for val in side[label])
            assert gt<=max_debit<=gt+Q(len(levels),H)
        # One product in G; check each planned same-type tier strictly funds.
        budgets={label:(max(row)+(gt+eps-max_debit)/(2*len(side)))/(gt+eps)
                 for label,row in side.items()}
        assert sum(budgets.values())<1
        for label,row in side.items():
            assert all(budgets[label]*(gt+eps)>need for need in row)
        # In the design the leftover G mass goes to a pure-G top label (not built here).
    print("offsets",','.join(map(str,beta)), "bonus",eps,"H components upper",H,
          "observed adverse counts",len(mass[0]),len(mass[1]))

run((0,Q(1,4),Q(3,5)),Q(1,12))
run((Q(4,5),Q(1,5),Q(1,3),Q(1,5),Q(3,5)),Q(1,18))
print("Many-offset correlated band, exact joint law, same-label funding: PASS")
