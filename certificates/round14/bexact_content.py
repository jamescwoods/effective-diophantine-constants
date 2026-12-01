"""A no-go for simultaneous support prime deletion at endpoint saturation."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil, comb, prod, floor
from itertools import product
import json
from bexact import factor_v,primes
def floor_v_binomial(a,b,p):
    c=a-b
    s=0
    while a:
        a//=p;b//=p;c//=p
        s+=a-b-c
    return s

def test(weights,degrees,vs,h,jmax,prime_list):
    E=sum(a*v for a,v in zip(weights,vs))-h
    assert E>=0 and all(v<=d for v,d in zip(vs,degrees))
    removed=[]
    for p in prime_list:
        if sum(d*(a%p) for d,a in zip(degrees,weights))+jmax>=h%p:continue
        assert (h+E)%p+jmax<h%p
        for j in range(jmax+1):
            assert floor_v_binomial(h+E,h-j,p)>0
        removed.append(p)
    return removed,E

def main():
    # All pairs of degrees 1..2, admissible content 0..d, exponents
    # 0..10, h>=3 through 20 and primes through 43, for four moments.
    PP=primes(43); cases=hits=0
    for ds in product((1,2),repeat=2):
        for vs in product(*(range(d+1) for d in ds)):
           for w in product(range(11),repeat=2):
            for h in range(3,min(20,sum(x*y for x,y in zip(vs,w)))+1):
                rem,E=test(w,ds,vs,h,3,PP)
                cases+=1; hits+=len(rem)
                assert all(comb(h+E,h-j)%prod(rem)==0 for j in range(4))
    print('small full prime-product gcd checks',cases,'prime hits',hits)
    for name in ('bsearch_profile.json','bsearch_cubic_best.json','bsearch_cubic_final.json','bsearch_win.json'):
        f=Path(__file__).with_name(name)
        if not f.exists():continue
        d=json.loads(f.read_text()); P=d['factors'];B=d['B']
        ds=[len(p)-1 for p in P];vs=[factor_v(p,5,1) for p in P]
        surplus=sum(a*v for a,v in zip(d['w'],vs))-B
        beta=(1+F(surplus,B))*(1+F(1,4*B))-1
        # E/n ≤ beta+2 sum v/n for the rounded program; the next
        # quantities record the limiting entropy ceiling with outward rounding.
        from bexact_pure_bound import series as arcs, L2,U2
        def ln_box(y):
            z=F(y);e=0
            while z>=2:z/=2;e+=1
            while z<1:z*=2;e-=1
            a,b=arcs(z)
            return a+min(e*L2,e*U2),b+max(e*L2,e*U2)
        lim=(1+beta)*ln_box(1+beta)[1]-beta*ln_box(beta)[0]
        print(name,'undilated 5-surplus numerator',surplus,'/',B,
              'limsup log Phi / h <',ceil(lim*10**16),'/ 1e16')
        W=[F(a,B)*(1+F(1,4*B)) for a in d['w']]
        for n in [*range(1,9),B*1009-160]:
            weights=[ceil(a*n) if j<4 else 2*ceil(a*n/2) for j,a in enumerate(W)]
            cut=max(n,sum(a*b for a,b in zip(ds,weights))+3-n)
            rem,E=test(weights,ds,vs,n,3,[1009] if n>8 else primes(cut))
            if n>8:
                assert rem==[1009]
                print('literal primed chamber gcd valuations',
                    [floor_v_binomial(n+E,n-j,1009) for j in range(4)])
if __name__=='__main__':main()
