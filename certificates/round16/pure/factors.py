"""Discover arithmetically cheap real-rooted integer factors by LLL. Numeric LP is diagnostic only."""
from itertools import combinations, product
from math import gcd, lcm, log
from functools import reduce
from pathlib import Path
import json, argparse
import sympy as S
import numpy as np
from scipy.optimize import linprog
from scipy.special import roots_chebyt
z=S.Symbol('z')
SURV=((9,12,14),(15,16,20),(33,42,44),(165,176,210))

def va(a,p):
    if not a:return 99999
    k=0
    while not a%p:k+=1;a//=p
    return k

def params(c):
    h,x,y=c
    e=(h*h,x*(2*h-x),y*(2*h-y))
    A=2*h*lcm(h,2*h,x,y,2*h-x,2*h-y)
    return A,e

def lll_catalog(c,degree=5):
    A,e=params(c)
    H,mid,L=e
    polyset={(-x,1) for x in e}
    def insert(poly):
        if not poly or poly.degree()<1:return
        for fac,ex in poly.factor_list()[1]:
            if fac.degree()<1 or fac.degree()>degree:continue
            if fac.degree()==1:
                if not L<=-fac.nth(0)/fac.nth(1)<=H:continue
            elif fac.count_roots(L,H)!=fac.degree():continue
            polyset.add(tuple(int(x) for x in reversed(fac.all_coeffs())))
    for d in range(2,degree+1):
      for k in range(0,d+1):
       a0=[A**max(0,k-j) for j in range(d+1)]
       for sample in (0,1,2):
        if sample==0:
            nodes=[round(L+(H-L)*i/(d+1)) for i in range(d+2)]
        elif sample==1:
            nodes=[round((L+H)/2+(H-L)/2*t) for t in roots_chebyt(d+2)[0]]
        else:
            nodes=sorted(set([L,mid,H]+[round(L+(H-L)*i/(2*d+1)) for i in range(2*d+2)]))
        Y=S.Matrix([[a0[j]*t**j for t in nodes] for j in range(d+1)])
        try: _,T=Y.lll_transform()
        except AssertionError:
            from sympy.polys.matrices import DomainMatrix
            # Fallback version available via the Python FLINT runtime.
            continue
        rr=T.tolist()
        vecs=rr+[list(x+y for x,y in zip(row,sign*np.array(row1,dtype=object))) for i,row in enumerate(rr) for row1 in rr[:i] for sign in (-1,1)]
        for row in vecs:
            g=reduce(gcd,[int(a*v) for a,v in zip(a0,row)])
            coeff=list(int(a*v)//g for a,v in zip(a0,row))
            if coeff[-1]<0:coeff=[-v for v in coeff]
            insert(S.Poly.from_list(coeff[::-1],z))
    for l in range(1,9):
        for root in range(l*L,l*H+1):
            if gcd(root,l)>1:continue
            if l==1 or A%root==0 or any(abs(root-l*v)<5 for v in e):
                polyset.add((-root,l))
    return sorted(polyset,key=lambda p:(len(p),p))

def screen(c,catalog,save):
    from math import comb
    A,e=params(c);H,mid,L=e;pr=list(S.factorint(A)); ds=[len(f)-1 for f in catalog];u=[va(A,p) for p in pr]
    vcs=np.array([[min(va(a,p)+j*up for j,a in enumerate(P) if a) for P in catalog]for p,up in zip(pr,u)])
    grid=np.array([L+(i+.37123)*(H-L)/880 for i in range(880)])
    def translate(p,h):
      return [sum(p[i]*comb(i,j)*h**(i-j) for i in range(j,len(p))) for j in range(len(p))]
    def vec(x):
      return np.asarray([np.log(np.maximum(1.e-24,abs(np.polynomial.polynomial.polyval(x-L,np.array(translate(p,L),dtype=float))))) for p in catalog]).T
    # both free-lcm and ordinary-lcm, shared profile and optional rational floor tests.
    bounds=[(0,None)]*len(catalog)+[(None,None)]+[(0,None)]*len(pr)+[(1,None)]
    q=len(pr);a=len(catalog);n=len(grid)
    mats=[np.c_[vec(grid),-np.ones(n),np.zeros((n,q+1))],np.c_[-vcs,np.zeros(q),-np.eye(q),np.zeros(q)],np.array([list(2*np.array(ds))+[0]*(q+1)+[-1],list(-np.array(ds))+[0]*(q+2)])]
    rhs=np.r_[np.log(grid),-np.array(u),2,-1]
    for fee in (0,1):
        o=np.r_[np.zeros(a),1,np.log(pr),fee]
        sol=linprog(o,A_ub=np.r_[mats[0],mats[1],mats[2]],b_ub=rhs,bounds=bounds,method='highs')
        assert sol.success
        nonzero=[(p,float(w)) for p,w in zip(catalog,sol.x) if w>1.e-8]
        print(c,'factors',len(catalog),'full-lcm' if fee else 'free-lcm','score',round(sol.fun,8),'profile',nonzero,flush=True)
        if not fee and save:
            sl=-sol.ineqlin.marginals
            rows=[[int(round(1e6*v)),int(round(1e8*w))] for v,w in zip(grid,sl) if w>1.e-9]
            meta=dict(c=c,pr=pr,grid=rows,g=list(map(float,sl[n:n+q])),eta=float(sl[-1]),catalog=catalog)
            Path(__file__).with_name(f'catalog{c[0]}.json').write_text(json.dumps(meta,separators=(',',':'))+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=5);ap.add_argument('--center',type=int);ap.add_argument('--save',action='store_true');args=ap.parse_args()
    for c in SURV:
        if args.center and c[0]!=args.center:continue
        catalog=lll_catalog(c,args.degree);screen(c,catalog,args.save)
