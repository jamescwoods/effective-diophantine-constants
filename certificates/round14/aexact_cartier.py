"""Exhaustive controls for the d-root simultaneous derivative criterion.

A polynomial differential in characteristic p has a primitive in F_p(x) iff
all coefficients in residue class p-1 vanish. The tests directly multiply
linear factors and inspect ALL degree classes for every moment.
"""
from itertools import product
from math import prod
from fractions import Fraction as F
import aexact

def mul_linear(poly, c, p):
    return [((poly[i-1] if i else 0) - c*(poly[i] if i<len(poly) else 0))%p for i in range(len(poly)+1)]
def audit_residues(p,roots):
    d=len(roots)
    assert len(set(c%p for c in roots))==d and p>d
    seen=mild=0
    sharp=None
    def rec(h, exponents):
        nonlocal seen,mild,sharp
        n=len(exponents)
        if n==d:
            exact = [not any(h[p-1-j::p]) for j in range(d-1)]
            assert all(exact)==(sum(exponents)<=p-d),(p,roots,exponents,exact)
            if all(exact): mild+=1
            if sharp is None and all(exact[:-1]) and not exact[-1] and min(exponents)>0 and sum(exponents)>=p:
                sharp=exponents[:]
            seen+=1
            return
        for e in range(p):
            rec(h,exponents+[e])
            if e<p-1:
                h=mul_linear(h,roots[n],p)
    rec([1],[])
    assert seen==p**d
    from math import comb
    assert mild==comb(p,d)
    return seen,mild,sharp

def test():
    for p,roots in [(5,[0,1,2]),(7,[0,1,2,3]),(11,[0,25,49,1225]),(7,[0,36,40,45,48]),(11,[0,36,40,45,48])]:
        cnt,low,sharp=audit_residues(p,roots)
        print('p',p,'roots',roots,'inputs',cnt,'all exact',low,'insufficient one fewer moment',sharp)
    case=B,n,a,b,c,p=4,2,3,1,2,11
    profile=[(0,a),(25,b),(49,c)]
    ee=aexact.support(n,p,profile,B)
    assert ee==-3
    ac,rs,rt=aexact.primitive(B*n,profile,n,2)
    assert rs.denominator==45416448 and rs.denominator%p==0
    print('E<0 alone fails for',case,'2pE',ee,'j=2 rational part',rs)
    profile=[(0,12),(25,14),(49,13)]
    n=14;B=25;p=13
    cut=max(B*n,2*(39-B)*n+3)
    assert p*p<=cut and aexact.support(n,p,profile,B)<-3
    maxvp=0
    for j in range(3):
        for co in aexact.primitive(n*B,profile,n,j):
            maxvp=max(maxvp,aexact.val(co.denominator,p))
    assert maxvp<=1
    print('square in lcm',p,cut,'largest ramification in rational rows',maxvp)
if __name__=='__main__':test()
