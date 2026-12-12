#!/usr/bin/env python3
"""Exact check of the rational game of Section 5.2 and of the logarithmic comparison.

It builds the game from x, y, z, checks the sector conditions at the rational endpoints
named in the text, and certifies the sign of (log y)(log z)-(log x)^2 by exact enclosures.
It does not construct a signal design or compute a least equilibrium; the equivalence of
implementation with the logarithmic comparison is proved in the text.

Supply x y z as rationals > 1, or no arguments for regression fixtures.
--dump-instance returns generated payoff table and product-target marginals.
UNRESOLVED denotes a sign not established at the given precision; this is
not a general algorithm for deciding equality of logarithmic products.
"""
import argparse
import json
from fractions import Fraction as F


def game(x, y, z):
    assert min(x, y, z) > 1
    rho = 4
    A, B, C = x*y**2, x**4*z**2, x**3
    LA, UA, LB = (A-1)/A, A-1, (B-1)/B
    kappa = LB/(4*rho*(1+UA))
    rlo, rhi = rho*LA/(4*B/3-1), rho*UA/LB
    t = rlo/(8*B*(1+rlo))
    d1, d2 = 1-1/A, 1-t
    b1, b2 = rho*d1, d2
    h = min(F(1), b1/B, b2/(A*C*(1+kappa)))/4
    a1, a2 = 3*h/4, 3*kappa*h/4
    g1, g2 = kappa*h/(4*b2), h/(4*b1)
    Y1f, Y2f = h*A*(C*(1+kappa)-t*B), h*B
    y1, y2 = (Y1f-a2)/b2, (Y2f-a1)/b1
    assert all(0 < q < 1 for q in (d1,d2,y1,y2))
    assert min(a1,a2,b1,b2,g1,g2) > 0
    assert b1/d1 == rho and b2/d2 == 1
    I, J = a1+b1*g2, a2+b2*g1
    assert (I,J) == (h,kappa*h)

    # For every reserve usage: log B <= Q <= log(4B/3), hence
    # rlo <= rho*log(A)/Q <= rhi. The smallest initial ratio is 3/(4*kappa).
    Uf, Vf = t*Y2f, Y1f/A
    assert 0 < Uf/Vf < rlo <= rhi < 3/(4*kappa)
    assert Y2f > I and Y1f > J
    # Favorable adoption probability is 1 for both players in own state.
    assert -(1-y1)*(1-d1) < 0 and -(1-y2)*(1-d2) < 0

    # Recover A,B,C from the generated model.
    recovered = 1/(1-d1), Y2f/I, (Uf+Vf)/(I+J)
    assert recovered == (A,B,C)
    payoff = {}
    for state in ('F1','F2','G'):
        payoff[state] = {}
        for i,j in ((0,0),(0,1),(1,0),(1,1)):
            v,w = {'F1': (a1+b1*j,-1+d2*i),
                   'F2': (-1+d1*j,a2+b2*i), 'G': (g1,g2)}[state]
            payoff[state][f'{i}{j}'] = (i*v,j*w)
    target = {'F1': (F(1),y2), 'F2': (y1,F(1)), 'G': (F(1),F(1))}
    data = {'prior': dict.fromkeys(target,F(1,3)),
            'payoffs': payoff, 'product_target_marginals': target}
    return recovered, data


def log_raw(x, terms):
    """Exact atanh lower sum and upper geometric remainder bound."""
    assert 1 <= x <= 2 and terms > 0
    u = (x-1)/(x+1)
    v = u*u
    p, S = u, F(0)
    for j in range(terms):
        S += p/(2*j+1)
        p *= v
    return 2*S, 2*(S+p/((2*terms+1)*(1-v)))


def log_bounds(x, terms):
    assert x >= 1
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**k:
        k -= 1
    L,U = log_raw(x/2**k, terms)
    l,u = log_raw(F(2), terms)
    return L+k*l, U+k*u


def bounds(x,y,z,A,B,C,terms):
    (xl,xu),(yl,yu),(zl,zu) = (log_bounds(q,terms) for q in (x,y,z))
    (al,au),(bl,bu),(cl,cu) = (log_bounds(q,terms) for q in (A,B,C))
    D = yl*zl-xu*xu, yu*zu-xl*xl
    R = (3*al*bl-cu*(bu+4*au))/12, (3*au*bu-cl*(bl+4*al))/12
    return max(D[0],R[0]), min(D[1],R[1])


def dependent_comparison(x,y,z):
    """If log x/log y=m/n, compare z**n vs x**m.

    In reduced terms n*v_p(x)=m*v_p(y), so m divides all v_p(x)
    and n divides all v_p(y). Each base >1 has a nonzero valuation
    bounded by numerator/denominator bit length. No factoring needed.
    """
    def bits(q):
        return max(q.numerator.bit_length(),q.denominator.bit_length())
    powers_y = {y**m:m for m in range(1,bits(x)+1)}
    for n in range(1,bits(y)+1):
        m = powers_y.get(x**n)
        if m is not None:
            a,b = z**n, x**m
            return (a>b)-(a<b)
    return None


def check_instance(x,y,z,terms,dump=False):
    (A,B,C), data = game(x,y,z)
    L,U = bounds(x,y,z,A,B,C,terms)
    assert L <= U
    sign = 1 if L>0 else -1 if U<0 else dependent_comparison(x,y,z)
    if sign==0:
        assert L <= 0 <= U
    word = {1:'YES',-1:'NO',0:'NO (equality)',None:'UNRESOLVED'}[sign]
    print(f'x={x}, y={y}, z={z}: sector PASS; {word}')
    if dump:
        print(json.dumps(data,default=str,indent=2))
        print('Exact determinant enclosure:',L,U)
    return sign


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('xyz',type=F,nargs='*')
    p.add_argument('--terms',type=int,default=16)
    p.add_argument('--dump-instance',action='store_true')
    a = p.parse_args()
    if a.terms<1 or (a.xyz and (len(a.xyz)!=3 or min(a.xyz)<=1)):
        p.error('supply no inputs or exactly three rationals >1; terms must be positive')
    if a.xyz:
        check_instance(*a.xyz,a.terms,a.dump_instance)
    else:
        for x,y,z,target in [(2,3,2,1),(2,3,F(4,3),-1),(2,2,2,0),(4,2,16,0)]:
            assert check_instance(F(x),F(y),F(z),a.terms,a.dump_instance)==target


if __name__ == '__main__':
    main()
