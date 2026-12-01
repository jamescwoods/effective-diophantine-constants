"""Adversarial degree perturbation certificate for the full-lcm S=70 method."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from interval_dual import SCALE,lg,proof
def logbounds(x):
    x=F(x)
    return tuple(F(y,SCALE) for y in lg(x.numerator,x.denominator))
def main():
    beta,phase,bonus=proof(Path(__file__).with_name('floor_sharp.json'))
    mu=F(4097,1000)
    # For d in [1,3], slopes use exactly the fixed dual for degree 3/2.
    for d,lower in [(F(1),4),(F(3,2),F(74,100000)),(F(3),F(1,4))]:
        c=(1+mu)*max(1,2*d-2)+logbounds(48)[0]+d*logbounds(d)[0]
        if d>1:c-=(d-1)*logbounds(d-1)[1]
        c-=max(0,2*d/3-1)*logbounds(F(50,48))[1]
        c+=d*beta+(d-1)*(bonus-mu*phase)
        assert c>lower
        print('degree',d,'directed budget floor / 1e-8:', c*10**8//1)
    small=1+logbounds(48)[0]-logbounds(100)[1]
    large=4+3*logbounds(F(49,4))[0]-logbounds(1225)[1]
    assert small>F(26,100) and large>4
    print('no uniform contraction outside (1,3): small / large endpoint excess in 1e-6',small*10**6//1,large*10**6//1)
    # Exact Möbius substitution and its inverse coefficient constraints for sample degrees,
    # using signed products of rational linear factors after normalization.
    from sympy import Poly, symbols
    t,u=symbols('t u');A=58800
    checked=0
    for n in range(1,9):
      for d in range(1,4*n+1):
        from math import gcd
        base=Poly((t-25)**(d//2)*(2*t-49)**(d-d//2),t)
        bj=[int(j) for j in base.shift(1225).all_coeffs()[::-1]]
        C=1
        from math import lcm
        for j in range(min(n,d+1)):
            h=A**(n-j);C=lcm(C,h//gcd(bj[j],h))
        qu=[F(b*C*(-A)**j,A**n) for j,b in enumerate(bj)]
        assert all(x.denominator==1 for x in qu) and all((qu[j]*A**(n-j) if n>=j else qu[j]/A**(j-n)).denominator==1 for j in range(d+1))
        for s in [F(-1),F(1,3),F(1),F(-71)]:
            tt=1225-F(A,49+s)
            z=sum(x*(49+s)**(d-j) for j,x in enumerate(qu))
            assert z==(49+s)**d*C*base.eval(tt)/A**n
        checked+=1
    print('finite positive-integer normalization and function identities across degrees:',checked)
if __name__=='__main__':main()
