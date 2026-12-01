"""Bai-weight raw-saddle diagnostics for the five specified Gaussian pairs."""
from fractions import Fraction as F
import cmath
from math import atan2, log, pi
import sympy as sp

Y=sp.symbols('y')
def run():
    a,b,c=1857,3714,5570
    for p,u,v in ((5,1,2),(13,7,4),(17,7,6),(25,17,6),(29,1,12)):
        assert p*p-u*u-v*v == 2*p*v
        # tan of the angle difference is exactly one. Positivity picks pi/4.
        assert p>u>0 and v>0
        assert abs(atan2(v,p-u)+atan2(v,p+u)-pi/4)<1e-12
        q=Y**2-2*(u*u-v*v)*Y+(u*u+v*v)**2
        fp=sp.Poly(a*q*(p*p-Y)+b*Y*sp.diff(q,Y)*(p*p-Y)+c*Y*q,Y)
        roots=sp.polys.polytools.intervals(fp,eps=sp.Rational(1,10**12))
        numreal=sum(d for (l,h),d in roots);assert numreal in (1,3)
        rs=sp.nroots(fp,n=30)
        pairs=[]
        for z in rs:
            z=complex(z)
            if z.imag>1e-16:continue
            h=z*z-2*(u*u-v*v)*z+(u*u+v*v)**2
            g=(a*log(abs(z))+b*log(abs(h)))/c-log(abs(p*p-z))
            pairs.append(f'{g:.8f}')
        print(f'P={p}, w=({u},{v}), real critical roots {numreal}, log saddle magnitudes sorted by real part:',', '.join(pairs))
if __name__=='__main__':run()
