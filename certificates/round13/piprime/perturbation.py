"""Exact local response of the prime window to any joint infinitesimal perturbation."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import lcm
def area(a,b,c,A,B,D,T):
    # Exact area for shifts A/T, B/T, penalty D/T, in [0,1).
    s=c-a-2*b
    assert s<0
    M=2*lcm(a,b,c,-s)*T
    O=[0,M]+[j*(M//c) for j in range(c+1)]
    O.extend(v for h in range(-1,a+3) if 0<(v:=((2*h-1)*T-2*A)*(M//(2*a*T)))<M)
    O.extend(v for h in range(-1,b+3) if 0<(v:=(h*T-B)*(M//(b*T)))<M)
    O=sorted(set(O)); add=0
    at=2*A*(M//T)+M;bt=2*B*(M//T);dt=2*D*(M//T)
    for l,u in zip(O,O[1:]):
        x=l+u
        r=(c*x)%(2*M)-(a*x+at)%(2*M)-2*((b*x+bt)%(2*M))-dt
        assert r%s==0 and (x-r//s)%2==0
        y=(x-r//s)//2
        add+=max(0,min(y,u)-l)
    return F(add,M)
@lru_cache(None)
def area0(a,b,c):return area(a,b,c,0,0,0,1)
def loss(a,b,c,al,be,d):
    al,be,d=map(F,(al,be,d))
    K=lcm(al.denominator,be.denominator,d.denominator)
    A,B,D=map(int,[al*K,be*K,d*K]);T=(1+abs(A)+abs(B)+abs(D))*2**45
    # Distinct unshifted candidate endpoints of affine pieces have denominator
    # <=2max(a,b,c,|s|); each displacement < 4*2^-45 in the computation.
    assert 16*max(a,b,c,abs(c-a-2*b))**2<2**43
    return (area0(a,b,c)-area(a,b,c,A,B,D,T))*T/K
def all_directions(a,b,c):
    s=c-a-2*b
    v=[(0,0,0),(-F(1,a),0,0),(0,-F(1,b),0),(F(1,s),F(2,s),F(1,s))]
    lines=[tuple(i-j for i,j in zip(v1,v2)) for v1,v2 in combinations(v,2)]
    points=set()
    for (a1,b1,c1),(a2,b2,c2) in combinations(lines,2):
        det=a1*b2-b1*a2
        if det:points.add((F(b1*c2-c1*b2,det),F(c1*a2-a1*c2,det)))
    # An affine cost on each cell reaches its minimum at a vertex or decreases
    # along a recession ray. Ray slopes are the same static loss with d=0.
    rays=set()
    for v1,v2,_ in lines:
        if v1 or v2:
            scale=max(abs(v1),abs(v2))
            rays.update([(F(v2,scale),F(-v1,scale)),(F(-v2,scale),F(v1,scale))])
    slopes=[loss(a,b,c,al,be,0) for al,be in rays]
    assert min(slopes)>=0
    best=min((loss(a,b,c,al,be,1),al,be) for al,be in points)
    return len(points),len(rays),best
if __name__=='__main__':
    print("Fixed-base losses per degree: Bai",loss(1857,3714,5570,0,0,1),"ZZ",loss(1,2,3,0,0,1))
    result=all_directions(1857,3714,5570)
    assert result==(7,12,(F(928,3095),F(-1,5),F(-2,5)))
    assert F(928,3095)>F(1,6)
    assert 3715%13 and all((3715*x**3-232119*x**2-928475*x-1160625)%13 for x in range(13))
    print("Bai joint perturbations, vertices/rays/minimum/optimal slopes:",result)
    print("Bai critical cubic has no root mod 13; loss 928/3095 > 1/6.")
