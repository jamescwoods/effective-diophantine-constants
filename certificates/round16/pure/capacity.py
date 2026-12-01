"""Two integer Chebyshev lower bounds for arbitrary reflected auxiliary polynomials."""
from fractions import Fraction
from math import gcd,lcm
from itertools import combinations
LIMIT=3000
def smooth(maximum):
    a=1
    while a<=maximum:
        b=a
        while b<=maximum:
            yield b
            b*=7
        a*=2

def ratio(n):
    i=j=0
    while n%2==0:i+=1;n//=2
    while n%7==0:j+=1;n//=7
    return i,j,n

def domains(cap):
    # Enumerate reduced odds A/B and distribute them among integer centers via 2h=d(A+B).
    vals=sorted(smooth(2*cap))
    buckets=[[] for _ in range(cap+1)]
    for a,b in combinations(vals,2):
        if gcd(a,b)>1 or a+b>2*cap:continue
        u,v,_=ratio(b);s,t,_=ratio(a)
        stride=1 if not (a+b)%2 else 2
        for d in range(stride,2*cap//(a+b)+1,stride):
            buckets[d*(a+b)//2].append((d*b,u-s,v-t))
    for h,bucket in enumerate(buckets):
        for (x,i,j),(y,k,l) in combinations(sorted(bucket),2):
            if i*l!=j*k and gcd(h,gcd(x,y))==1:yield h,x,y

def full_cover():
    proofs=0;provisional=[];half=0
    for h,x,y in domains(LIMIT):
        A=2*h*lcm(2*h,h,x,y,2*h-x,2*h-y)
        top=h*h;bottom=y*(2*h-y)
        assert A%top==A%bottom==0
        ulo,uhi=A//top,A//bottom
        tcap=Fraction(top-bottom,4)
        slope=Fraction(uhi-ulo,4*uhi)
        assert tcap>1 and 0<slope<1
        # Split at fixed rational D/n=k/512; certify F>=1.79 in BOTH halves.
        bound=Fraction(179,100);scale=512
        lo=0;hi=8*scale
        target=(top*bound)**scale
        assert tcap**hi>target
        while hi-lo>1:
            v=(hi+lo)//2
            if tcap**v>target:hi=v
            else:lo=v
        if (Fraction(uhi)/bound)**scale*slope**hi>1:
            proofs+=1
            half+=h<=1500
        else:provisional.append((h,x,y))
    assert (proofs,half,provisional)==(461,300,[(9,12,14),(15,16,20),(33,42,44),(165,176,210)])
    print('all-auxiliary Chebyshev exclusions: 461 of 465 primitive reflected triples through h=3000; 300 of 304 through h=1500')
    print('strict multiplicative excess >179/100 per index even with free lcm. Surviving domains:',provisional)
if __name__=='__main__':full_cover()
