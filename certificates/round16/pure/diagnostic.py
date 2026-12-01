"""Exact lower witness for each of the eight rounded exploratory pure profiles (asymptotic physical cost, via a point)."""
from fractions import Fraction as Q
from math import lcm,floor,isqrt
from pathlib import Path
import json
from rational import log,ev,vp
from chambers import chambers
def value(profile):
    h=profile['center'];x,y={9:(12,14),15:(16,20),33:(42,44),165:(176,210)}[h]
    A=2*h*lcm(2*h,h,x,y,2*h-x,2*h-y);lo=y*(2*h-y);hi=h*h
    ws=[(a,Q(w,profile['scale'])) for a,w in profile['items']];deg=sum(w*(len(f)-1) for f,w in ws)
    assert deg>1
    primes=[p for p in range(2,A.bit_length()**2) if A%p==0 and all(p%i for i in range(2,isqrt(p)+1))]
    assert A==__import__('math').prod(p**vp(A,p) for p in primes)
    fee=sum(max(0,vp(A,p)-sum(w*min(vp(v,p)+vp(A,p)*i for i,v in enumerate(f) if v) for f,w in ws))*log(p)[0] for p in primes)
    # Grid only chooses a witness. Its numerical value plays no role in the certified inequality.
    from math import log as approx
    best=-1.e50
    for j in range(1000):
        z=lo+(hi-lo)*Q(3*j+1,3000)
        vals=[abs(ev(f,z)) for f,w in ws]
        if not all(vals):continue
        v=sum(float(w)*approx(t) for t,(f,w) in zip(vals,ws))-approx(z)
        if v>best:q=z;best=v
    U=sum(w*log(abs(ev(f,q)))[0] for f,w in ws)-log(q)[1]
    L=max(1,2*(deg-1))
    assert not chambers(profile)
    # Explicit envelope permits 0.000001 relative error; any exceptional prime powers absorb into the strict slack.
    return q,(U+fee+Q(999999,1000000)*L-Q(20001,1000000))
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('screened.json').read_text())
    for row in data:
        z,a=value(row); print(row['center'],row['family'],'rank-local physical example',z,'liminf log/n >',floor(10**4*a)/10000);assert a>Q(61,100)
