"""Exact rational reverse schedule, forward incentive check and weak deformation (Section 3).

Usage: python3 -I -B check_multistate.py
"""
from fractions import Fraction as Q
from math import prod
from copy import deepcopy

N = 3
FULL = (1 << N) - 1
# Coefficients of x1, x2, x1*x2, x3, x1*x3, x2*x3, x1*x2*x3.
G1 = list(map(Q, [1,2,Q(1,2),3,Q(1,4),Q(3,4),Q(1,16)]))
B1 = list(map(Q, [3,4,-Q(1,4),5,-Q(1,2),-Q(3,4),Q(1,8)]))
G2 = list(map(Q, [2,1,Q(2,3),Q(5,2),Q(1,3),Q(1,5),Q(1,10)]))
B2 = list(map(Q, [4,3,-Q(1,5),4,-Q(2,5),-Q(1,2),Q(1,10)]))

def u(c, z):
    return sum(c[k-1]*prod(z[i] for i in range(N) if k & (1<<i))
               for k in range(1, FULL+1))

def du(c, z, i):
    return sum(c[k-1]*prod(z[j] for j in range(N) if j != i and k & (1<<j))
               for k in range(1,FULL+1) if k & (1<<i))

def without(z, mask):
    return [Q(0) if mask & 1<<i else z[i] for i in range(N)]

def check_primitives(states):
    for sign, p, c in states:
        assert p>0
        for i in range(N):
            for s in range(FULL+1):
                z = [Q(bool(s & 1<<j)) for j in range(N)]
                g = du(c,z,i)
                assert g>0
                for j in range(N):
                    if j != i and z[j] == 0:
                        zz=z[:]; zz[j]=1
                        assert sign*(du(c,zz,i)-g)>=0

def cut(states,z,A):
    return sum(sign*p*(u(c,row)-u(c,without(row,A)))
               for (sign,p,c), row in zip(states,z))

def lows(states,z):
    return [sum(sign*p*(1-row[i])*du(c,row,i)
                for (sign,p,c),row in zip(states,z)) for i in range(N)]

def reverse_chart(states,target):
    z = deepcopy(target)
    paid, child_count = [], 0
    def avail(i, sign):
        return [j for j,(sg,_,_) in enumerate(states) if sign==sg and z[j][i]>0]
    def block(S):
        nonlocal child_count
        while any(S & (1<<i) and avail(i,-1) for i in range(N)):
            i=next(i for i in range(N) if S & (1<<i) and avail(i,-1))
            while avail(i,-1):
                G=avail(i,1); B=avail(i,-1)
                assert G
                g,b=G[0],B[0]
                _,p,c=states[g]; _,pb,cb=states[b]
                rho=p*du(c,z[g],i)/(pb*du(cb,z[b],i))
                stop=min(z[g][i], z[b][i]/rho)
                J=None
                for A in range(1,FULL+1):
                    if A & (1<<i):
                        continue
                    speed=rho*pb*du(cb,without(z[b],A),i)-p*du(c,without(z[g],A),i)
                    assert speed>=0
                    if speed:
                        t=cut(states,z,A)/speed
                        assert t>=0
                        if t<stop:
                            stop,J=t,A
                if stop:
                    z[g][i]-=stop
                    z[b][i]-=rho*stop
                    paid.append((i,g,b,stop,rho*stop))
                    assert all(cut(states,z,A)>=0 for A in range(FULL+1))
                if J is not None:
                    active=sum(1<<i for i in range(N) if any(row[i] for row in z))
                    T=S & J & active
                    assert T and not(T & 1<<i) and cut(states,z,T)==0
                    child_count+=1
                    assert child_count<=N-1
                    block(T)
                    assert all(not(row[j]) for row in z for j in range(N) if T & (1<<j))
    block(FULL)
    assert all(not any(row) for (sg,_,_),row in zip(states,z) if sg<0)
    assert len(paid)<=N*len(states)-1
    return z,paid[::-1],child_count

def forward(states, leftover, stages, expected, original, eps=None):
    z = deepcopy(leftover)
    for i,g,b,dx,dy in stages:
        _,p,c=states[g]; _,pb,cb=states[b]
        base=p*du(c,original[g],i)*dx
        old_price=pb*du(cb,original[b],i)
        true_g=p*du(c,z[g],i)*dx
        true_b=pb*du(cb,z[b],i)
        if eps is None:
            new_dy=dy
        else:
            assert old_price*dy==base
            new_dy=(1-eps)*old_price*dy/true_b
            assert new_dy<=dy
        assert true_g>true_b*new_dy
        z[g][i]+=dx; z[b][i]+=new_dy
        original[g][i]+=dx; original[b][i]+=dy
    assert original==expected
    assert all(v<=0 for v in lows(states,z))
    return z

# Two genuinely distinct favorable and two genuinely distinct adverse potentials.
states=[(1,Q(3,10),G1),(1,Q(1,5),G2),(-1,Q(1,4),B1),(-1,Q(1,4),B2)]
check_primitives(states)
target=[list(map(Q,row)) for row in ((Q(1,4),Q(1,3),Q(2,5)),
                                  (Q(1,5),Q(1,5),Q(1,5)),
                                  (Q(1,12),Q(1,14),Q(1,13)),
                                  (Q(1,15),Q(1,16),Q(1,17)))]
min_cut=min(cut(states,target,A) for A in range(1,FULL+1))
assert min_cut>0 and max(lows(states,target))<0
hard=[(sg,p*(Q(999,1000) if sg==1 else 1),c) for sg,p,c in states]
left,stages,children=reverse_chart(hard,target)
assert forward(states,left,stages,target,deepcopy(left))==target
print("Four distinct states: exact strict cut", min_cut, "paid labels", len(stages), "child calls", children)
# Weak two-state boundary: the non-singleton pair cut is exactly tight.
states=[(1,Q(1,2),G1),(-1,Q(1,2),B1)]
target=[[Q(1,4)]*3,[Q(1,10),Q(2805,20116),Q(1,16)]]
assert cut(states,target,3)==0
assert all(cut(states,target,A)>0 for A in range(1,FULL+1) if A!=3)
left,stages,children=reverse_chart(states,target)
assert children>=1 and len(stages)<=2*N-1
for eps in (Q(1,10),Q(1,100),Q(1,1000)):
    got=forward(states,left,stages,target,deepcopy(left),eps)
    assert got[0]==target[0] and got[1]!=target[1]
    assert all(x<=y for x,y in zip(got[1],target[1]))
print("Weak two-state pair cut: paid path", [i+1 for i,*_ in stages], "strict deformation and lows PASS")
