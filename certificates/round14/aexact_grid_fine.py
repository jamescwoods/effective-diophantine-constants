"""Sharpen the directed finite-grid floor using six Sturm and periodic integration checks."""
from fractions import Fraction as F
from math import ceil,floor
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from aexact_grid import logs
from mesh_data import chambers
import asearch_interval as ar

def finish(a,b,c,B):
    d=max(F(1),2*(F(a+b+c,B)-1))
    p=chambers(B,(a,b,c),'A')
    J=12000
    unit=10**23
    ub=lb=0
    for l,r in p:
        den=l.denominator*r.denominator
        lo=l.numerator*r.denominator;hi=r.numerator*l.denominator;dt=B*den
        for i in range(J):
            u=lo+dt*i;v=hi+dt*i
            if i==0 and u*d<den:
                u=max(l,1/d)
                term=ceil(unit*(1/u-1/r)) if r>u else 0
            else:
                term=(unit*(hi-lo)*den+u*v-1)//(u*v)
            ub+=term
            lb+=max(0,term-1)
        # sum_{i>=J} (r-l)/(B*i+l)^2 <= integral_{J-1}^infty
        ub+=ceil(unit*(r-l)/(B*(B*(J-1)+l)))
        lb+=floor(unit*(r-l)/(B*(B*J+r)))
    upper=F(ub,unit)
    ar.set_profile([((1,0),a),((1,-25),b),((1,-49),c)],B,F(25))
    sg=ar.stationary([a,b,c],B);st=ar.sturm(sg)
    U=None; V=None; Uplus=None; Vplus=None
    for low,high in ((0,25),(25,49),(1225,10000)):
        assert ar.variations(st,low)-ar.variations(st,high)==1
        l,r=F(low),F(high);sign=ar.signat(sg,l)
        for _ in range(68):
            mid=(l+r)/2
            if ar.signat(sg,mid)==sign:l=mid
            else:r=mid
        if low<1225:
            q=ar.logprofile(l,l)[0]
            U=q if U is None else max(U,q)
            qplus=ar.logprofile(l,r)[1]
            Uplus=qplus if Uplus is None else max(Uplus,qplus)
        else:
            assert 1225<l<r<79**2 and 44**2<70*28
            Vplus=ar.dot_log(ar.W,[r,r-25,r-49])[1]-ar.log2_bounds(l-1225)[0]
            V=ar.dot_log(ar.W,[l,l-25,l-49])[0]-ar.log2_bounds(r-1225)[1]
    assert d>=upper
    C=ar.dot_log(ar.contents(ar.W),ar.primes)[0]+(d-upper)/ar.ULOG2
    nu=F('4.05293148')
    margin=V+nu*U+(1+nu)*C
    assert margin>0
    Cplus=ar.dot_log(ar.contents(ar.W),ar.primes)[1]+(d-F(lb,unit))/ar.LOGLN2
    if (a,b,c,B)==(13,14,14,27):
        assert (Vplus+Cplus)/(-Uplus-Cplus)<F("4.052932")
    else:
        nup=F("4.052932")
        assert V+nup*U+(1+nup)*C>0
    assert min(-U-C,-Uplus-Cplus)>0
    return floor(margin*10**12),floor(10**9*(V+C)/(-U-C)),ceil(10**9*(Vplus+Cplus)/(-Uplus-Cplus))
if __name__=='__main__':
    target=4052932
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'grid'
        run(['g++','-O3','-std=c++17',str(Path(__file__).with_name('aexact_grid.cpp')),'-o',str(exe)],check=True)
        r=run([str(exe),str(target),'60','1000000'],input=logs(),capture_output=True,text=True)
        assert r.returncode==1
        pending=[tuple(map(int,line.split()[1:])) for line in r.stdout.splitlines() if line.startswith('unresolved ')]
        summary=next(l.split() for l in r.stdout.splitlines() if l.startswith('threshold'))
        assert int(summary[-1])==len(pending) and int(summary[-3])==1_936_769
    print(r.stdout.strip())
    for prof in pending:
        slack,low,high=finish(*prof)
        print("refined",prof,"slack in 1e-12 units",slack,"score interval in 1e-9 units",low,high)
    print('Confirmed ideal score > 4.05293148 throughout finite weight box; (13,14,14;27) is its unique minimizer.')
