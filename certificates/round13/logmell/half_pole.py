"""Exact rational form and independent half-pole quadrature."""
from fractions import Fraction as F
from math import comb,factorial,lcm,prod
import mpmath as mp

def differences(x):
    ds=[]
    while x:
        ds.append(x[0]);x=[b-a for a,b in zip(x,x[1:])]
    return ds

def run():
    mp.mp.dps=155
    for a,b in [((3,4,5),(0,1,2)),((2,3,4,5),(0,1,2,3)),((1,1,2,3,3),(0,0,1,2,2))]:
        for n in range(1,9):
            s=[(i+j)*n for i,j in zip(a,b)];D=sum(s)
            vals=[prod(comb(r+bi*n,si) for bi,si in zip(b,s)) for r in range(D+1)]
            A=prod(F(prod(2*bi*n-1-2*k for k in range(si)),2**si*factorial(si)) for bi,si in zip(b,s))
            assert A.denominator==2**(2*D-sum(si.bit_count() for si in s))
            coeffs=differences([F(y-A,2*r+1) for r,y in enumerate(vals[:-1])])
            B=F(4,3)*sum(F(v,3**i) for i,v in enumerate(coeffs))
            C=4**D*3**D*lcm(*range(1,2*D+2,2))
            assert (C*A).denominator==(C*B).denominator==1
            if n<=2:
                delta=differences(vals)
                def integrand(t):
                    z=t*t/4; u=z/(1-z)
                    return mp.polyval(delta[::-1],u)/(1-z)
                I=mp.quad(integrand,[0,mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75'),1])
                H=mp.mpf(A.numerator)/A.denominator*mp.log(3)+mp.mpf(B.numerator)/B.denominator
                assert abs(I/H-1)<mp.mpf('1e-110')
        print(f'{len(a)} factors: half-pole denominator, cleared pairs n=1..8, rational quadrature n=1,2 < 1e-110 relative.')
if __name__=='__main__':run()
