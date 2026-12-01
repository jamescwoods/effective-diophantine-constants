"""Exact final tail certificate and independent prime-deletion/lookup checks."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
from math import factorial,lcm,prod,isqrt
import sys
from prime_sweep import lut_text
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'two'))
import verify_two as mc

def tail():
    # For x>=2^37, x>=e^25, Table 8 + RS yield 1-1/125000 as a theta lower coefficient.
    assert 37*mc.LN2.lo>25 and 47*mc.LN2.lo>30
    assert F('0.00000350306')+F('1.4262')/isqrt(2**37)<F(1,125000)
    assert 2**47//1001>=2**37 and 7*1001**2<2**47
    grid=10**18; mass=0
    for h in range(1000):
        for lo,hi in mc.MASK:
            saving=(1-F(1,125000))/(h+lo)-(1+F(2,10**8))/(h+hi)
            mass+=int(max(0,saving)*grid)
    c=7*(1+F('0.0000003'))-mc.LN2.lo-F(mass,grid)
    r=F(1,10**9);assert (33+21*52)*mc.LN2.hi<r*2**47
    E=F('9.6168819473')-c-r;G=F('20.070258138')+c+r
    assert 8<E<9 and G/E<F('2.5751')
    T=2*10**15
    assert T/E>2**47 and (F('2.5751')-G/E)*T>G+G/E
    print('All n>=2^47: deleted log/n >',mass//10**10,'/1e8; G/E upper in billionths',-(-(G/E)*10**9//1))
    print('All ln(q)>=2e15: exponent 2.5751; prefactor 1-ln(2).')

def small_primes():
    from sympy import primerange
    Q=1<<27
    tab=list(map(int,lut_text().split()))
    assert tab[0]<=mc.LN2.lo*Q<mc.LN2.hi*Q<tab[0]+1
    # Raw table lower logs round down. Atanh shift loss for t<=1/3
    # in 56-bit units bounded by <1e-12 before flooring to Q.
    assert F(2,37)*F(1,3)**37/(1-F(1,9))+F(3000,1<<56)<F(1,Q)
    # Check independent integration and every small prime-power divisor in the uniform product.
    for n in range(1,11):
        v,den,vals=mc.polynomials(n)
        perm=list(permutations((0,1,2)))
        base=prod(factorial(j*n) for j in (3,5,7))
        ratios=[F(prod(factorial((i+b)*n) for i,b in zip((3,4,5),x)),base) for x in perm]
        def vprime(x,p):
            c=0
            while x%p==0:c+=1;x//=p
            return c
        full=prod(p**max(vprime(x.numerator,p)-vprime(x.denominator,p) for x in ratios) for p in primerange(2,7*n+1))
        norm=F(lcm(*range(1,7*n+1)),2**n*full)
        for j in range(3):
            A=mc.half_value([F(i)**j*a for i,a,b in vals])
            B=mc.half_value([F(i)**j*b+(j*F(i)**(j-1)*a if j else 0) for i,a,b in vals])
            assert (norm*A).denominator==(norm*B).denominator==1
    print('All six full factorial ratios and three derivative rows pass at n=1,...,10.')

if __name__=='__main__':
    tail()
    small_primes()
