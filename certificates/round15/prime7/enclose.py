"""Outward rational enclosures of all logarithms used by the exact grid screen."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
Q=10**7
@lru_cache(None)
def ln(x):
    x=F(x);k=x.numerator.bit_length()-x.denominator.bit_length();v=x/F(2)**k
    if v<1:k-=1;v*=2
    def step(v):
        t=(v-1)/(v+1);N=16
        a=sum(2*t**(2*j+1)/(2*j+1) for j in range(N))
        return a,a+2*t**(2*N+1)/((2*N+1)*(1-t*t))
    a,b=step(v);c,d=step(F(2));lo=a+k*(c if k>=0 else d);hi=b+k*(d if k>=0 else c)
    return (lo*Q).__floor__(),(hi*Q).__ceil__()
def main():
    here=Path(__file__).parent
    for es in [(21,24,27,28),(54,56,63,72),(56,63,72,84),(54,56,63,64)]:
        rows=[[ln(F(p))[0] for p in (2,3,7)]]
        for l,h in zip(es,es[1:]):
            for j in range(1,16):
                x=F(l)+F(j,16)*(h-l)
                rows.append([ln(abs(x-e))[0] for e in es]+[ln(x)[1]])
        (here/('logs%d.txt'%(64 if es[-1]==64 else es[0]))).write_text('\n'.join(' '.join(map(str,row)) for row in rows)+'\n')
if __name__=='__main__':main()
