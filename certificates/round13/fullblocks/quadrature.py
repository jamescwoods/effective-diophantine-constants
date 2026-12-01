"""Physical half-contour quadrature for the first two literal Bai blocks, i-integral convention.
Usage: python quadrature.py [--dump /path/to/fullblocks.dat]. Without --dump, reconstruct N=1,2.
"""
import argparse
from fractions import Fraction
from pathlib import Path
import mpmath as mp
SCALE=9400
def rows(path):
    result={}
    if path:
        for line in Path(path).read_text().splitlines():
            n,j,a,b,c,d=line.split()
            if int(n)<=2:result[int(n),int(j)]=(Fraction(int(a,16),int(b,16)),Fraction(int(c,16),int(d,16)))
    else:
        from reconstruct import pi_box, recover
        from residue import pi_coefficients
        lo,hi=pi_box()
        for n in (1,2):
            co=pi_coefficients(1857*n,3714*n,5570*n)
            pairs,_,_=recover(n,lo,hi,co)
            for j,v in enumerate(pairs):result[n,j]=v
    return result
def integrate(vertices,panels,degree,digits):
    with mp.workdps(digits):
        vertex=[mp.mpc(x,y) for x,y in vertices]
        nodes=mp.mp._gauss_legendre.calc_nodes(degree,mp.mp.prec)
        scale=mp.mpf(2)**SCALE
        totals=[mp.mpc(0)]*6
        absval=[mp.mpf(0)]*6
        for left,right in zip(vertex,vertex[1:]):
            half=(right-left)/(2*panels)
            for h in range(panels):
                mid=left+(2*h+1)*half
                for s,weight in nodes:
                    t=mid+half*s
                    y=t*t;d=25-y;v=y*(y*y+6*y+25)**2
                    g=scale*v**1857/d**5570
                    base=5*weight*half/d
                    for n in (1,2):
                        base*=g
                        term=base
                        for j in range(3):
                            k=(n-1)*3+j
                            totals[k]+=term;absval[k]+=abs(term)
                            term*=y
        # i times the integral from conjugate w to w equals -2 Im integral(0,w).
        return [-2*z.imag for z in totals], [x/abs(z.imag) for x,z in zip(absval,totals)]
def run(path):
    rr=rows(path)
    with mp.workdps(30000):
        exact=[]
        for n in (1,2):
            for j in range(3):
                a,b=rr[n,j]
                val=mp.mpf(a.numerator)/a.denominator+mp.pi*b.numerator/b.denominator
                exact.append(mp.ldexp(val,n*SCALE))
    vs=[('0','0'),('-.354032364455','1.430058385615'),('-1','2')]
    alt=[('0','0'),('-.1594','.6436'),('-.3521','1.4293'),('-.612','1.661'),('-1','2')]
    out1,c1=integrate(vs,64,6,155)
    out2,c2=integrate(alt,48,6,165)
    with mp.workdps(155):
        for k,(val,z1,z2,ratio1,ratio2) in enumerate(zip(exact,out1,out2,c1,c2)):
            n=1+k//3;j=k%3
            err=max(abs(z1/val-1),abs(z2/val-1),abs(z1/z2-1))
            print('N',n,'j',j,'scaled value',mp.nstr(val,30),'maximum relative error exponent',int(mp.ceil(mp.log10(err))),'conditioning <',int(mp.ceil(max(ratio1,ratio2))),flush=True)
            assert err<mp.mpf('1e-110')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--dump')
    run(ap.parse_args().dump)
