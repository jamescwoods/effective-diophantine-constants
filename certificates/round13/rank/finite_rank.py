"""Fixed-index moment rank and exact Gaussian endpoint primitives for Bai's core."""
from fractions import Fraction as F
from math import comb, gcd, isqrt, lcm, prod
import hashlib
import mpmath as mp


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def multiply(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i+j] += a*b
    return trim(out)


def power(p, n):
    if n == 0:
        return [1]
    half = power(p, n//2)
    ans = multiply(half, half)
    return multiply(ans, p) if n % 2 else ans


def translate(p, h):
    return [sum(p[k]*comb(k, i)*h**(k-i) for k in range(i, len(p)))
            for i in range(len(p))]


def quotient(p, d):
    # All divisors used here have leading coefficient +1 or -1.
    rem = list(p)
    out = [0]*max(0, len(p)-len(d)+1)
    while len(rem) >= len(d):
        i = len(rem)-len(d)
        c = rem[-1]*d[-1]
        out[i] = c
        for j, a in enumerate(d):
            rem[i+j] -= c*a
        trim(rem)
    return out


def cmul(u,v):
    (a,b),(c,d)=u,v
    return (a*c-b*d,a*d+b*c)


def cpow(z,n):
    if n<0:
        a,b=z
        return cpow((F(a,a*a+b*b),F(-b,a*a+b*b)),-n)
    if n == 0:
        return (1,0)
    w=cpow(z,n//2)
    w=cmul(w,w)
    return cmul(w,z) if n%2 else w


def primes(d):
    return [p for p in range(2,d+1) if all(p%r for r in range(2,isqrt(p)+1))]


def removable(a,b,c,d,top):
    result=[]
    for p in primes(d):
        if p in (2,5) or p*p<=d:
            continue
        lo=a%p
        hi=lo+top+2*(b%p)+p-1-(c%p)
        if lo+(((p-1)//2-lo)%p)>hi:
            result.append(p)
    return result


def vp(value, p):
    if not value:
        return float("inf")
    def order(x):
        z=0
        while x%p==0:
            z+=1
            x//=p
        return z
    value=F(value)
    return order(value.numerator)-order(value.denominator)


def primitive(a,b,c,j,aux=()):
    # R_j = 5 y^(a+j) (y²+6y+25)^b aux(y)/(25-y)^(c+1).
    poly=[0]*(a+j)+power([25,6,1],b)
    for factor, count in aux:
        poly=multiply(poly,power(factor,count))
    num=[0]*(2*len(poly)-1)
    num[::2]=[5*x for x in poly]
    den=power([25,0,-1],c+1)
    polypart=quotient(num,den)
    translated=translate(num,-5)
    Laurent=[sum(translated[d]*F(comb(c+c-r-d,c),10**(c+1+c-r-d))
                 for d in range(min(len(translated),c-r+1))) for r in range(c+1)]
    # i times the integral of the polynomial from -1-2i to -1+2i.
    rat=-2*sum(F(v,k+1)*cpow((-1,2),k+1)[1] for k,v in enumerate(polypart))
    for r in range(1,c+1):
        # Primitive of paired terms is c_r ((5-t)^(-r) -(5+t)^(-r))/r.
        rat-=2*F(Laurent[r],r)*(cpow((6,-2),-r)[1]-cpow((4,2),-r)[1])
    return F(rat),-Laurent[0]/2,polypart,Laurent


def rankrec(a,b,c,j):
    # L(y) = (25-y)(y²+6y+25). U_j from its log derivative.
    L=multiply([25,-1],[25,6,1])
    W=[(2*j+1+2*a+2*i)*x for i,x in enumerate(L)]
    for i,x in enumerate(multiply([0,6,2],[25,-1])):
        W[i]+=2*b*x
    for i,x in enumerate([0,25,6,1]):
        W[i]+=2*(c+1)*x
    assert W[-1]==-(2*j+2*len(L)-2+2*(a+2*b)-2*c-1)
    return W


def audit(alt=False):
    mp.mp.dps=170
    observed=0
    digest=hashlib.sha256()
    depth = 12 if alt else 32
    for n in range(1,depth+1):
        if alt:
            a,b,c=n,2*n,(5570*n+1856)//1857
        else:
            a,b,c=1857*n//5570,3714*n//5570,n
        D=max(c,2*(a+2*b-c)+4)
        H=10*b-5*c
        assert a+b>=c-1 and H<=4*b
        primes_n=removable(a,b,c,D,2)
        phi=prod(primes_n)
        clear=25*F(2)**(4-(H//2))*F(lcm(*range(1,D+1)),phi)
        rows=[]
        for j in range(6 if n<=8 else 3):
            rat,coef,pp,laurent=primitive(a,b,c,j)
            rows.append((rat,coef))
            for r,v in enumerate(laurent):
                assert 2*vp(v,2)>=H+3*r-2
                assert vp(v,5)>=2*(a+j+b-c)+r
            if j<3:
                assert (clear*rat).denominator==(clear*coef).denominator==1
                for p in primes_n:
                    for r,v in enumerate(laurent):
                        if r%p==0: assert vp(v,p)>=1
                    for i,x in enumerate(pp):
                        if (i+1)%p==0: assert x%p==0
                observed+=len(primes_n)
                digest.update(f"{n},{j},{clear*rat},{clear*coef}\n".encode())
            if n<=2 and j<3:
                def f(v):
                    t=mp.mpc(-1,v)
                    return -5*t**(2*(a+j))*(t**4+6*t**2+25)**b/(25-t**2)**(c+1)
                numerical=mp.quad(f,[-2,-1,0,1,2])
                exact=mp.mpf(rat.numerator)/rat.denominator+mp.pi*coef.numerator/coef.denominator
                assert abs(numerical-exact)<mp.mpf('1e-130')*abs(exact)
            if n<=8:
                assert abs(rows[j][1])==abs(laurent[0])/2
        assert any(rows[0][0]*u[1]!=rows[0][1]*u[0] for u in rows[1:3]) or rows[1][0]*rows[2][1]!=rows[1][1]*rows[2][0]
        if n<=8:
            for j in range(3):
                co=rankrec(a,b,c,j)
                for coordinate in range(2):
                    assert sum(v*rows[j+k][coordinate] for k,v in enumerate(co))==0
    name="Ceiling bridge" if alt else "Floor profile"
    print(name+":",depth,"exact 3-row ranks; 48 coordinate recurrence tests at n=1..8")
    print("Exact 2,5 and finite-field primitive checks:",3*depth,"cleared rows;",observed,"row-prime divisibility certificates")
    print("Six endpoint quadratures at n=1,2: relative errors below 1e-130")
    print("SHA256 of exact integer rows:",digest.hexdigest())
    if alt:
        return
    # Extra symmetric factor, repeated roots and colliding roots; independently test rank.
    for P in ([1,0,1],[25,6,1],[0,1],[25,0,1]):
        for n in (1,2):
            d=3+len(P)-1
            data=[primitive(n,2*n,3*n,i,[(P,n)])[:2] for i in range(d)]
            assert any(u[0]*v[1]!=u[1]*v[0] for u in data for v in data)
    print("Eight auxiliary-factor rank controls, including repeated roots")

if __name__=="__main__":
    audit()
    audit(alt=True)
