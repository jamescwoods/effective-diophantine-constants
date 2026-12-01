"""9289 direct log(3) half-plane profiles. All certificate decisions integer."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, permutations
from math import gcd
import numpy as np
Q=1<<30
S=1<<80
E=10**5
T=1024
def ceildiv(a,b):return -(-a//b)
def rawatanh(a,b):
    x=a*S//b;p=x;v=0
    for j in range(40):
        v+=p//(2*j+1);p=(p*x//S)*x//S
    return 2*v
LOG2=rawatanh(1,3)
@lru_cache(None)
def logq(a,b=1):
    j=0
    while a>=2*b:b*=2;j+=1
    while a<b:a*=2;j-=1
    return (j*LOG2+rawatanh(a-b,a+b))*Q//S
def rawatan(a,b):
    if a<0:return -rawatan(-a,b)
    x=a*S//b;p=x;v=0
    for j in range(52):
        v+=(1 if j%2==0 else -1)*(p//(2*j+1))
        p=(p*x//S)*x//S
    return v
PI=16*rawatan(1,5)-4*rawatan(1,239)
def at(a,b):
    if a<0:return -at(-a,b)
    if a>b:return PI//2-at(b,a)
    if 2*a>b:return PI//4+rawatan(a-b,a+b)
    return rawatan(a,b)
L2=logq(2);L3=logq(3);P=PI*Q//S
@lru_cache(None)
def atom(i,j):
    # i,j are eight times the horizontal and vertical coordinates.
    lh=logq(i*i+j*j,64)//2; an=at(i,j)*Q//S
    return i*lh+j*an,lh
@lru_cache(None)
def table(limit):
    cuts=sorted(set(F(i,h) for h in range(1,limit+1) for i in range(h+1)))
    upper=[0]
    for x,y in zip(cuts[1:-1],cuts[2:]):
        aa,bb=x.numerator,x.denominator
        cc,dd=y.numerator,y.denominator
        z=0
        for h in range(T):
            # (1+eps)/(h+x) - (1-eps)/(h+y), ceiling on fixed grid.
            xl=aa+h*bb;yr=cc+h*dd
            z+=ceildiv(Q*((E+1)*bb*yr-(E-1)*dd*xl),E*xl*yr)
        upper.append(z)
    floors=np.array([[h*x.numerator//x.denominator for x in cuts[:-1]] for h in range(limit+1)],dtype=np.int64)
    return floors,np.array(upper,dtype=np.int64)
def clearing(a,b):
    h=len(a);s=np.asarray(a)+np.asarray(b);l=int(max(s));d=sum(a)+sum(b)
    floors,upper=table(l)
    opts=list({tuple(sorted(i+j for i,j in zip(a,bb))) for bb in set(permutations(b))})
    best=np.max(np.sum(floors[opts],axis=1),axis=0)-np.sum(floors[s],axis=0)
    assert best[0]==0 and min(best)>=0 and max(best)<h
    # 1/Q extra covers O(sqrt(n)log(n)/n) from prime powers for n>=2^190.
    return l*Q*(E-1)//E-int(best@upper)-ceildiv((h-1)*Q*(E+1),E*T)+d*(L2-2)-b[-2]*(L3+2)-2
def run(h,ma,mb,approved):
    R=np.arange(0,8*ma+1,dtype=np.int64)[:,None];Y=np.arange(1,48,dtype=np.int64)[None,:]
    def feat(k,sgn,t):
        return np.array([[atom(8*k+sgn*i,j)[t] for j in range(1,48)] for i in range(8*ma+1)],dtype=np.int64)
    left={i:feat(i,-1,0) for i in range(1,ma+1)}
    dl={i:feat(i,-1,1) for i in range(1,ma+1)}
    right={j:feat(j,1,0) for j in range(mb+1)}
    dr={j:feat(j,1,1) for j in range(mb+1)}
    total=0;least=F(900)
    for a in combinations_with_replacement(range(1,ma+1),h):
        for bb in combinations_with_replacement(range(mb+1),h-1):
            b=(0,)+bb
            if gcd(*a,*b)!=1:continue
            total+=1;c=clearing(a,b);d=sum(a)+sum(b)
            grad=-L3+sum(dr[j]-dl[i] for i,j in zip(a,b))
            val=-R*L3-2*P*Y+sum(left[i]+right[j]-8*(i+j)*logq(i+j) for i,j in zip(a,b))
            # Convexity in the line position for each test ordinate Y.
            lower=val+np.minimum(-R*grad,(8*min(a)-R)*grad)+8*c-65536
            rate=F(int(np.max(lower[:8*min(a)+1])),8*Q*d)
            assert rate>approved,(a,b,rate)
            if rate<least:least=rate;arg=a,b
    print(h,total,'minimum certified normalized cost >',int(least*10**5),'* 10^-5','at',arg)
    return total
if __name__=='__main__':
    assert 0<P<4*Q and 0<L2<Q and Q<L3<2*Q
    assert sum(run(*s) for s in [(3,9,5,F(5,100)),(4,7,3,F(9,100)),(5,5,2,F(28,100))])==9289
