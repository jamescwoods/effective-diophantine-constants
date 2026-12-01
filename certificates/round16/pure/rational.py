"""Exact atanh logarithms and primitive signed Sturm chains for the four-moment certificates."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import pairwise
from math import floor,ceil,prod
import sympy as sy
X=sy.Symbol("x")
GRID=10**22
def ev(c,x):
    y=0
    for a in reversed(c): y=y*x+a
    return y

@lru_cache(None)
def mantlog(x):
    """1 <= x <= 2. Rational enclosure of log x using atanh series."""
    z=(x-1)/(x+1)
    val=y=z;s=z*z
    for j in range(1,27):
        y*=s; val+=y/(2*j+1)
    val*=2
    rest=2*y*s/(55*(1-s))
    return (Q(floor(val*GRID), GRID),Q(ceil((val+rest)*GRID),GRID))
L2,H2=mantlog(Q(2))
def log(x):
    x=Q(x);assert x>0
    e=x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**e: e-=1
    m=x/(Q(2)**e); assert 1<=m<2
    l,u=mantlog(m)
    return (l+min(e*L2,e*H2),u+max(e*L2,e*H2))

def vp(x,p):
    if not x: return 10**20
    v=0
    while not x%p: x//=p;v+=1
    return v
def pes(z):return sy.Poly(sum(k*X**j for j,k in enumerate(z)), X)
