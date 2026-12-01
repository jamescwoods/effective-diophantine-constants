"""Exact primitives at the requested finite indices, with independent direct quadrature."""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, lcm, gcd
import mpmath as mp
import sympy as sp
from contours import CASES

T=sp.symbols('T')
Q=T**4+6*T*T+25
D=25-T*T
P=2*T**6-125*T**4-500*T*T-625

def gm(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def gp(z,k):
    if k<0:
        d=z[0]*z[0]+z[1]*z[1]
        return gp((F(z[0],d),F(-z[1],d)),-k)
    out=(F(1),F(0))
    while k:
        if k%2:out=gm(out,z)
        z=gm(z,z); k//=2
    return out

def forms(a,b,c,j,lead=1,h=0):
    top=sp.Poly(lead*T**(2*(a+j))*Q**b*P**h,T)
    bottom=sp.Poly(D**(c+1),T)
    quo,rem=top.div(bottom)
    rational=sum((F(int(sp.numer(co)),int(sp.denom(co)))*2*gp((-1,2),i+1)[1]/(i+1) for (i,),co in quo.terms()),F(0))
    coef=F(0)
    # pole at 5 via T=5-s is identical by symmetry to pole at -5.
    taylor=[]
    for k in range(c+1):
        taylor.append(sum(int(co)*comb(deg,k)*5**(deg-k)*(-1)**k for (deg,),co in top.terms() if deg>=k))
    for r in range(c+1):
        e=c+1-r
        d=sum((F(taylor[i]*comb(c+r-i,r-i),10**(c+1+r-i)) for i in range(r+1)),F(0))
        if e==1:
            coef=d/2
        else:
            rational+=2*d*(gp((6,-2),1-e)[1]-gp((4,2),1-e)[1])/(e-1)
    return rational,coef


def quadrature(a,b,c,j,lead,h,mid, pair):
    def fun(t):
        return lead*t**(2*(a+j))*(t**4+6*t*t+25)**b*(2*t**6-125*t**4-500*t*t-625)**h/(25-t*t)**(c+1)
    s=mp.mpc(*mid); end=mp.mpc(-1,2)
    if pair:
        return 2*mp.im(mp.quad(lambda t:end*fun(t*end),[0,1]))
    return 2*mp.im(mp.quad(lambda t:s*fun(t*s)+(end-s)*fun(s+t*(end-s)),[0,1]))

def mpfr(x): return mp.mpf(x.numerator)/x.denominator

def profile(a,tag):
    if tag=='ZZ':return a,2*a,3*a,5,0,CASES['ZZ'][1]
    if tag=='Bai':return a,2*a,(5570*a+1856)//1857,1,0,CASES['Bai'][1]
    raise ValueError(tag)

def vpad(x,p):
    if not x: return 10**9
    num,den=abs(x.numerator),x.denominator
    a=0
    while num%p==0:num//=p;a+=1
    while den%p==0:den//=p;a-=1
    return a

def replay():
    mp.mp.dps=170
    for tag in ['ZZ','Bai']:
        hsh=sha256();max_error=mp.mpf(0)
        for n in range(1,9):
            a,b,c,lead,h,mid=profile(n,tag)
            rows=[forms(a,b,c,j,lead,h) for j in range(3)]
            assert any(x*v-y*u for x,y in rows for u,v in rows)
            for j,(r,s) in enumerate(rows):
                hsh.update(str((r,s)).encode())
                if n<=2:
                    expected=mpfr(r)+mpfr(s)*mp.pi;assert expected
                    for path in [0,1]:
                        out=quadrature(a,b,c,j,lead,h,mid,path)
                        loss=abs(out-expected)/abs(expected)
                        max_error=max(max_error,loss)
                        assert loss<mp.mpf('1e-125')
        print(tag,'24 exact Fraction rows, rank at n=1..8; 12 quadratures n=1,2, relative error <1e-125; sha256',hsh.hexdigest())

if __name__=='__main__':replay()
