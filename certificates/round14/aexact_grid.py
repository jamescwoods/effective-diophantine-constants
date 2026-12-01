"""Certify a finite negative result via rational log bounds and integer prime chambers."""
from fractions import Fraction as F
from functools import lru_cache
from math import floor,ceil
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

def logpart(r):
    assert 0<=r<=F(1,3)
    n=16
    s=sum(2*r**(2*i+1)/(2*i+1) for i in range(n))
    return s,s+2*r**(2*n+1)/((2*n+1)*(1-r*r))
def logs():
    ll,uu=logpart(F(1,3));L=[]
    for i in range(1,1226):
        k=i.bit_length()-1
        a,b=logpart(F(i-2**k,i+2**k))
        L.append(f'{i} {floor(10**10*(a+k*ll))} {ceil(10**10*(b+k*uu))}')
    return '\n'.join(L)+'\n'
if __name__=='__main__':
    import sys
    with TemporaryDirectory() as out:
        exe=Path(out)/'aexact_grid'
        run(['g++','-O3','-std=c++17',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
        run([str(exe),*sys.argv[1:]],input=logs(),text=True,check=True)
