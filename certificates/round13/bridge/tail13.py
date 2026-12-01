"""Final analytic range, joining the finite π prefactor cover without a gap."""
from fractions import Fraction as F
from math import isqrt
from prime_pi import lut_text

def safe_logs():
    t=F(1,3); ln=sum(2*t**(2*k+1)/(2*k+1) for k in range(40))
    hi=ln + 2*t**81/(81*(1-t*t))
    assert F('.6931471805599453')<ln<hi<F('.69314718055994532')
    assert (2**27*ln).__floor__()==(2**27*hi).__floor__()==93032639
    assert F(2,37)*t**37/(1-t*t)+F(3000,2**56)<F(1,2**27)
    assert int(lut_text().splitlines()[0])==93032639
    return ln,hi

def main():
    ln,lg=safe_logs()
    n0=1<<48
    # All endpoints exceed 2^37, all selected primes exceed sqrt(4n+10).
    cutoff=1800;assert n0>(cutoff+1)*(1<<37) and n0>6*(cutoff+1)**2
    assert 37*ln>25 and 48*ln>30
    eps=F(1,125000); assert F('0.00000350306')+F('1.42620')/isqrt(2**37)<eps
    u=F(2,10**8); one=F(1); mass=0; grid=10**23
    for h in range(cutoff):
        val=(1-eps)/(h+F(1,2))-(1+u)/(h+F(2,3))
        mass+=max(0,(grid*val).__floor__())
    # psi(4n+10) and floor(5n/2) costs. Fixed archimedean prefactors are < e^100.
    psi_err=F('0.000000287549')
    clearing=(4+F(10,n0))*(1+psi_err)-F(5,2)*ln+lg/n0-F(mass,grid)
    E=F('3.5247729')-clearing-F(100,n0)
    G=F('9.992034')+clearing+F(100,n0)
    t0=10**15
    assert F('1.9')<E<F('2') and (t0+1)/E>n0
    nu=G/E+(1+1/E)*G/t0
    print('tail log2 prefactor pi-3: start ln(q)=',t0,'ZZ real-linear cost ceil(1e8*nu)=',-(-nu*10**8).__floor__())
    # n=ceil((ln(q)+1)/E) yields q|I|<1/2, nG<=nu ln(q).
    assert nu<F('6.105') and F(1,2)>F(22,7)-3
if __name__=='__main__':main()
