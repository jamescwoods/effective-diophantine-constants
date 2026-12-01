"""Independent Taylor residues for all eight literal full Bai blocks."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
import sys

def mul(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,pi in enumerate(p):
        for j,qj in enumerate(q): out[i+j]+=pi*qj
    return out

def deriv(p):
    return [i*v for i,v in enumerate(p) if i]

def pi_coefficients(a,b,c):
    # In X=(t+5)/10, t^2=25 f^2 and t^4+6t^2+25=400 g.
    f=[1,-2]; g=[2,-14,39,-50,25]; h=[1,-1]
    d=mul(mul(f,g),h)
    terms=[(2*a,mul(deriv(f),mul(g,h))),(b,mul(deriv(g),mul(f,h))),(-(c+1),mul(deriv(h),mul(f,g)))]
    u=[sum(w*p[j] for w,p in terms) for j in range(6)]
    prev=[0]*5+[2**b]
    for n in range(1,c+1):
        v=sum((u[i-1]-(n-i)*d[i])*prev[-i] for i in range(1,min(6,n)+1))
        entry,rem=divmod(v,2*n)
        assert rem==0
        prev=prev[1:]+[entry]
    fac=Fraction(-25**a*400**b,4*10**(2*c))
    results=[]
    for j in range(3):
        scalar=sum(comb(2*j,i)*(-2)**i*prev[-1-i] for i in range(min(2*j,c)+1))
        results.append(fac*25**j*scalar)
    return results

def run(dump):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rank'))
    from finite_rank import primitive
    for c in range(1,13):
        a=c//3;b=2*c//3
        exact=pi_coefficients(a,b,c)
        assert all(v==primitive(a,b,c,j)[1] for j,v in enumerate(exact))
    print('Independent pole expansion agrees with 36 small partial-fraction residues.')
    for n in range(1,9):
        res=pi_coefficients(1857*n,3714*n,5570*n)
        raw=''.join(f'{n} {j} {b.numerator:x} {b.denominator:x}\n' for j,b in enumerate(res))
        if dump:
            with open(dump,'a',encoding='ascii') as out: out.write(raw)
        print('block',n,'coefficient bits',max(abs(b.numerator).bit_length() for b in res),'SHA256',sha256(raw.encode('ascii')).hexdigest(),flush=True)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--dump',help='write all 24 exact residues in signed hexadecimal')
    a=p.parse_args()
    if a.dump: Path(a.dump).write_text('')
    run(a.dump)
