"""Exact rational primitives by a weak lattice first, then check every saved prime."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isqrt, lcm, prod
from pathlib import Path
from residue import pi_coefficients

BITS=356000

def split(u2,lo,hi):
    if hi-lo==1:
        q=(2*lo+3)*u2
        return -(2*lo+1),q,q
    mid=(lo+hi)//2
    p,q,v=split(u2,lo,mid)
    a,b,s=split(u2,mid,hi)
    return p*a,q*b,v*b+p*s

def arctan_box(u):
    # First omitted alternating term < 2^(-BITS-8).
    power=(u*u).bit_length()-1
    n=(BITS+9+power-1)//power
    _,q,v=split(u*u,0,n)
    down=(v<<BITS)//(u*q)
    return down-1,down+2

def pi_box():
    a,b=arctan_box(5);c,d=arctan_box(239)
    return 16*a-4*d,16*b-4*c

def prime_data(a,b,c):
    d=max(c,2*(a+2*b-c)+4)
    marks=bytearray(b'\1')*(d+1);marks[:2]=b'\0\0'
    for p in range(2,isqrt(d)+1):
        if marks[p]: marks[p*p::p]=bytes(1+(d-p*p)//p)
    primes=[p for p,ok in enumerate(marks) if ok]
    pp=[]; winners=[]
    for p in primes:
        pk=p
        while pk<=d//p:pk*=p
        pp.append(pk)
        if p<=5 or p*p<=d: continue
        start=a%p
        if start+2+2*(b%p)+p-1-c%p < start+((p-1)//2-start)%p:
            winners.append(p)
    return prod(pp),winners,[p for p in primes if p>5 and p*p>d]

def recover(n,lo,hi,coeffs):
    a,b,c=1857*n,3714*n,5570*n
    l,primes,large_primes=prime_data(a,b,c)
    norm=25*Fraction(2)**(4-(10*b-5*c)//2)*l
    weak=norm*5**4*2**(c//2)
    # The proven path estimate gives |I_j|<64*2^(-floor(1.69C)), all j<=2.
    assert Fraction(169,100)*Fraction(694,1000)<Fraction('1.17454394')
    assert 8*64*weak < 1<<(169*c//100)
    denom=1<<BITS
    exact=[];final=norm/prod(primes)
    for B in coeffs:
        w=weak*B
        assert w.denominator==1
        low,up=sorted((-w.numerator*lo,-w.numerator*hi))
        # Weak clearing and integral smallness put weak*A in this interval.
        small=denom//8
        q=-(-(low-small)//denom)
        assert q==(up+small)//denom
        A=q/weak
        assert (final*A).denominator==(final*B).denominator==1
        exact.append((A,B))
    # Test the converse at THESE EIGHT indices only. A p in the top
    # squarefree range is individually removable iff all rational
    # denominators are p-integral. The integer normalizer already pays it.
    assert any(exact[i][0]*exact[j][1]!=exact[j][0]*exact[i][1]
               for i in range(3) for j in range(i))
    all_den=lcm(*(v.denominator for pair in exact for v in pair))
    actual=[p for p in large_primes if all_den%p!=0]
    assert actual==primes
    return exact,len(primes),len(large_primes)

def main(dump,residues):
    lo,hi=pi_box()
    print('Pure integer Machin enclosure width:',hi-lo,'units of 2^-'+str(BITS))
    rows={}
    if residues:
        for line in Path(residues).read_text().splitlines():
            n,j,a,b=line.split()
            rows[int(n),int(j)]=Fraction(int(a,16),int(b,16))
    if dump:Path(dump).write_text('')
    for n in range(1,9):
        co=[rows[n,j] for j in range(3)] if residues else pi_coefficients(1857*n,3714*n,5570*n)
        exact,ct,cases=recover(n,lo,hi,co)
        precision=[]
        for aa,bb in exact:
            common,coeff=(aa.numerator*bb.denominator)<<BITS,bb.numerator*aa.denominator
            x,y=sorted((common+coeff*lo,common+coeff*hi))
            assert x*y>0
            guaranteed=(min(abs(x),abs(y))//(y-x)).bit_length()-1
            assert guaranteed>=60000
            precision.append(guaranteed)
        raw=''.join(f'{n} {j} {a.numerator:x} {a.denominator:x} {b.numerator:x} {b.denominator:x}\n' for j,(a,b) in enumerate(exact))
        if dump:
            with open(dump,'a',encoding='ascii') as fp:fp.write(raw)
        print('block',n,'p^2>D primes',cases,'joint deletions',ct,'additional',0,'relative bits',min(precision),'primitive SHA256',sha256(raw.encode()).hexdigest(),flush=True)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--dump');p.add_argument('--residues')
    a=p.parse_args();main(a.dump,a.residues)
