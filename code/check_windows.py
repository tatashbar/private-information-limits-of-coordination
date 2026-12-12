"""Rational instances of the window inequalities of Theorem 14 (Section 6).

These inequalities hold in general by short algebra; the program checks the constants.
Usage: python3 -I -B check_windows.py
"""
from fractions import Fraction as Q
for L in range(1,40):
    hi=Q(1,L); lo=Q(1,L+1)
    delta=(hi+lo)/2
    d=(hi-lo)/2
    r=1-L*delta
    wave=2*r*(delta-r)
    eps=delta*delta/4096
    assert wave>=d/2 and d>=delta*delta/4
    assert 120*eps < d/2
    assert 120*(hi*hi/4096)<2*hi*hi
for J in range(2,15):
    for k in range(1,32):
        delta=Q(k,32*J)
        assert 2*delta*(1-J*delta)>=min(delta,1/Q(J)-delta)
for h in (1,8,16,64):
    L=2**h
    d=Q(1,L)
    eps=d*d/4096
    assert 120*eps < 2*Q(1,L*L)
print("Rational midpoint exclusions, truncated windows, and exponential label controls: PASS")
