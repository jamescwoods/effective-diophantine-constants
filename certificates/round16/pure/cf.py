"""Direct all-m optimal-prefactor bridge for log_2(7). Reconstruct witnesses rather than storing 67 MB of numerators."""
from fractions import Fraction
from bridgelib import bands

def fixlog(c,bits):
    t=(1<<bits)//c; s=0; k=0
    while t:
        s+=t//(2*k+1); t//=c*c;k+=1
    return 2*s,2*s+4*k+4

def small():
    bits=8500; base=1<<bits
    a,b=fixlog(3,bits+32); c,d=fixlog(15,bits+32)
    left=3*base-(d*base+a-1)//a
    right=3*base-c*base//b
    assert 0<right-left<=2
    n,D=left,base;pn,p,qm,q=0,1,1,0
    while D:
        h,r=divmod(n,D);pp,qq=h*p+pn,h*q+qm
        m=max(2,q)
        if q and m<qq and m<=2**2048:
            dist=abs(q*left-p*base)-(right-left)*2**2048
            assert dist>0 and 4*m**5*dist**2>base**2
        if qq>2**2048:break
        pn,p,qm,q=p,pp,q,qq;n,D=D,r
    else:raise AssertionError('incomplete')
    print('2 through 2^2048: |k-m theta| > 1/(2 m^(5/2))')
def bridge():
    small()
    rows=list(bands(2048,2**24,7))
    assert rows[0][0]==2048 and rows[-1][1]==2**24 and all(r[1]==t[0] for r,t in zip(rows,rows[1:]))
    for j,u,bb in rows:
        assert bb<6*j
        print('CF certified log2(m) band',j,u,'witness bits',bb,flush=True)
if __name__=='__main__':bridge()
