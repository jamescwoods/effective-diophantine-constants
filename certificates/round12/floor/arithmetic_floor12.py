"""Directed dual check for the Salikhov fixed-degree arithmetic floor.
All logs, potentials, interval endpoints, and comparisons use integers or rational numbers.
SymPy supplies only polynomial factorization and rational isolations.
"""
from fractions import Fraction as F
from math import comb, isqrt
from functools import lru_cache
from pathlib import Path
import json
import sys
import sympy as sy

SCALE=2**52
def ceildiv(a,b):
    return -((-a)//b)

def normalize(n,d):
    k=n.bit_length()-d.bit_length()
    if k>=0:d<<=k
    else:n<<=-k
    if n<d:n*=2;k-=1
    assert d<=n<=2*d
    return n,d,k

def unitlog(n,d):
    # On 1<=n/d<=2, the atanh series from j=0 to 19 has residual < 1/SCALE.
    # Each recurrence uses directed integer arithmetic in units of 1/SCALE.
    a=n-d;b=n+d
    ylo=a*SCALE//b;yhi=ceildiv(a*SCALE,b)
    vlo,vhi=ylo,yhi;lo=hi=0
    yl2=ylo*ylo//SCALE;yu2=ceildiv(yhi*yhi,SCALE)
    for j in range(20):
        lo+=vlo//(2*j+1);hi+=ceildiv(vhi,2*j+1)
        vlo=vlo*yl2//SCALE;vhi=ceildiv(vhi*yu2,SCALE)
    assert 2*9*SCALE < 8*41*3**41
    return 2*lo,2*hi+1

LN2=unitlog(2,1)
@lru_cache(maxsize=500000)
def lg(n,d=1):
    assert n>0 and d>0
    n,d,k=normalize(n,d);l,u=unitlog(n,d)
    return l+k*LN2[int(k<0)],u+k*LN2[int(k>=0)]

def vp(x,p):
    if x==0:return None
    j=0
    while x%p==0:
        j+=1;x//=p
    return j

def content(coeff,p,h):
    d=len(coeff)-1
    beta=[sum(coeff[d-j]*comb(j,i)*(-49)**(j-i) for j in range(i,d+1)) for i in range(d+1)]
    return min(vp(z,p)+i*h for i,z in enumerate(beta) if z)
def proof(cert=None,ratio=1,trial_mu=None,verbose=True):
    if cert is None:cert=Path(__file__).with_name('floor_witness.json')
    data=json.loads(Path(cert).read_text())
    N=data['N'];S=data['den'];mu=F(trial_mu) if trial_mu else F(data['mu'])
    a,b=mu.numerator,mu.denominator
    rad=SCALE//N; fine=N*ratio;dx=SCALE//fine
    assert SCALE%fine==0 and SCALE%N==0
    centers=[((2*i+1)*rad-SCALE,w) for i,w in data['sigma']]
    assert sum(w for x,w in centers)==S and all(w>=0 for x,w in centers)
    heads= [((7,2),(5,2),(2,4),(3,1))][0]
    levels=[(p,j) for p,u in heads for j in range(1,u+1)]
    layers=len(data['eta'])==len(levels)
    if not layers:levels=list(heads)
    R=sy.Symbol('x')
    libs=[]; total=0; caps=[F(0)]*len(levels)
    for coeff,v in data['lam']:
        assert v>=0
        pp=sy.Poly.from_list(coeff,R);assert pp.is_irreducible and coeff[0]>0
        assert pp.primitive()[0]==1 and tuple(coeff) not in [q[0] for q in libs]
        d=len(coeff)-1;total+=d*v
        roots=[]
        for (l,u),mult in pp.intervals(eps=sy.Rational(1,4*SCALE)):
            assert mult==1 and -1<=l<=u<=1
            roots.append((int(sy.floor(l*SCALE)),int(sy.ceiling(u*SCALE))))
        assert len(roots)==d
        vals=[]
        for j,(p,h) in enumerate(levels):
            t=content(coeff,p,h);vals.append(t)
            if layers:
                prev=content(coeff,p,h-1)
                nex=content(coeff,p,h+1)-t if (p,h+1) in levels else 0
                jump=t-prev-nex;assert jump>=0
                caps[j]+=v*jump
            else:caps[j]+=F(v*t,h)
        libs.append((tuple(coeff),v,d,lg(coeff[0]),roots,vals))
    assert total<=S*(1+mu)
    eta=data['eta'];assert all(0<=v<=w for v,w in zip(eta,caps))
    def pot_dist(d):
        v=max(d,rad)
        return lg(v+isqrt(v*v-rad*rad),2*SCALE)[0]
    # arcsine potential lower at a fixed point or throughout an interval
    @lru_cache(maxsize=None)
    def core(distance):
        return pot_dist(distance)
    def pot(l,u):
        return sum(w*core(max(0,l-x,x-u)) for x,w in centers)//S
    def g(l):return 2*lg(49*SCALE+l,48*SCALE)[0]//3
    def residual(l,u):
        lowers=a*pot(l,u)//b+g(l)
        for _,w,_,lc,roots,_ in libs:
            upp=lc[1]+sum(lg(max(abs(l-v),abs(u-q)),SCALE)[1] for q,v in roots)
            lowers-=ceildiv(w*upp,S)
        return lowers
    B=min(residual(-SCALE+2*i*dx,-SCALE+2*(i+1)*dx) for i in range(fine))
    for _,v,d,lc,roots,cnt in libs:
        q=sum(a*pot(l,u)//b+g(l) for l,u in roots)+(a+b)*lc[0]//b
        q-=sum(ceildiv(vd*t*lg(p)[1],S) for vd,t,(p,h) in zip(eta,cnt,levels))
        B=min(B,q//d)
    # A rational lower bound for the net excess in J+mu U relative to zero.
    c=F(1)+mu+F(lg(72)[0],SCALE)+F(lg(3)[0],2*SCALE)-mu*F(lg(50)[1],2*SCALE)
    c+=mu*F(sum(w*lg(50*SCALE,49*SCALE+x+rad)[0] for x,w in centers),2*S*SCALE)
    c+=F(3*B,2*SCALE)
    c+=F(sum(v*h*lg(p)[0] for v,(p,h) in zip(eta,levels)),2*S*SCALE)
    if verbose:print(f"mu={float(mu):.7f}, partition={N}, residual bins={fine}, test factors={len(libs)}, net log margin exceeds {int(c*10**8)/10**8:.8f}" if c>=0 else f"negative {float(c)}")
    return c
if __name__=="__main__":
    assert proof(*([sys.argv[1]] if len(sys.argv)>1 else []),ratio=int(sys.argv[2]) if len(sys.argv)>2 else 1,trial_mu=sys.argv[3] if len(sys.argv)>3 else None)>0
