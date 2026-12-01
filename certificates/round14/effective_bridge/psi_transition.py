"""Sieve upper intercepts for the finite homogeneous bridge."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,check_output
from fractions import Fraction as F
def up_log(n,d):
    S=1<<54
    c=lambda a,b:-(-a//b)
    z=c(S*(n-d),n+d)
    z2=c(z*z,S);total=0;v=z
    for i in range(20):
        total+=c(2*v,2*i+1);v=c(v*z2,S)
    total+=c(2*v*S,41*(S-z2))
    return c(total,1<<27)
def main():
 with TemporaryDirectory() as td:
    p=Path(td);l=p/'lut';l.write_text('\n'.join(map(str,[up_log(2,1)]+[up_log(8192+i,8192) for i in range(8192)])))
    exe=p/'sieve';run(['g++','-O3','-std=c++17',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
    data=check_output([str(exe),str(l)],text=True)
    for line in data.splitlines():
        ratio,A,C,G=map(int,line.split())
        # Above N: theta <(1+eps)x; prime powers via first 8 degrees,
        # tail <= log2(x)*x^(1/9). All relative terms and -A/x for A<0
        # decrease for x>=N. Round fractional roots UP at N=2^30.
        x=1<<30
        roots=[]
        for j in range(2,10):
            y=1
            while y**j<x:y+=1
            roots.append(y)
        rt=sum(roots[:-1])+30*roots[-1]
        eps=F('0.0000000193378')
        ok=(F(1,ratio)-eps)*x+min(0,A,C)>(1+eps)*rt
        assert ok
        print(ratio,A,C,G)
if __name__=='__main__':main()
