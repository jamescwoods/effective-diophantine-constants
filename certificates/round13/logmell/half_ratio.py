"""Any rational normalizer: I/|A| on the bounded 3-,4-,5-factor catalogue."""
from itertools import combinations_with_replacement as cwr
from math import gcd
import numpy as np
from profile_barrier import logq,Q
# Sample a term r=Rn with integer R. This applies at EVERY n, avoiding mesh divisibility.
def xlog(k):
    if k==0:return 0
    return k*logq(k)
def run(h,ma,mb):
    count=0; successes=0;least=100000000; misses=[]
    x=np.array([xlog(i) for i in range(90)],dtype=np.int64)
    for a in cwr(range(1,ma+1),h):
        R=np.arange(max(a),71,dtype=np.int64)
        for small in cwr(range(mb+1),h-1):
            b=(0,)+small
            if gcd(*a,*b)!=1:continue
            count+=1
            d=sum(a)+sum(b)
            value=sum(x[R+y]-x[R-z]-x[z]-x[y] for z,y in zip(a,b))-R*logq(4)-10000
            vmax=int(max(value))
            if vmax<=0:misses.append((a,b));continue
            successes+=1;least=min(least,vmax*100000//(d*Q))
    print('factors',h,'positive intervals',successes,'of',count,'smallest positive rate/d times 100000 >',least)
    return misses
if __name__=='__main__':
    failures=sum((run(*p) for p in [(3,9,5),(4,7,3),(5,5,2)]),[])
    print('uncertified by the rational-normalizer test:',failures)
    assert failures
    assert all(not any(b) for a,b in failures)
