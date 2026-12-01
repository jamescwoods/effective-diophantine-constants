"""Join individual finite-index estimates by their actually covered height ranges."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import heapq
from mesh_data import ROOT,generate
U9={23:3861990342,25:3872157076,27:3880800484}
V9={23:6747960156,25:6727518098,27:6710100019}
q=F(1,3); lo2=sum(2*q**(2*j+1)/(2*j+1) for j in range(32))
L=10**12; inv_ln2=(1442695040889+1)
assert inv_ln2*lo2>L
def rows(B):
    V=V9[B]*1000; U=U9[B]*1000
    for l in (ROOT/('m%d.in.samples'%B)).open():
        N,c=map(int,l.split())
        assert N%B==0
        pole=4*N-7*(B+1)//2*(N//B)
        # E, G rounded to integer bits, 7 bits normalize both poles by 70.
        cost=(7+pole)*L+c*inv_ln2
        E=(U*N-cost)//L-18
        G=(V*N+cost+L-1)//L+25
        if E>0:yield G,E
def tails():
    # For N>=2^42 banked B=27 rate already adequate for the joins after
    # recomputing the explicit 176-interval analytic upper bound here.
    B=27;a=13
    slope=generate(B,[a,14,14],'A','check_temp',[])
    (ROOT/'check_temp.in').unlink()
    clear=F(10,27)+slope*F(inv_ln2,L)
    E=F(U9[B],10**9)-clear;G=F(V9[B],10**9)+clear
    # log C has extra < 7 bits. Choose ceil((t+25)/(BE)) first reaching target.
    return ceil(E*(1<<42)),G/E,ceil(32+B*G+25*G/E)
def main():
    import numpy as np
    cut,rate,loss=tails()
    # Numerical sorting only uses Python/NumPy signed 64-bit integers here (G<2^47).
    data=np.fromiter((a for B in (23,25,27) for row in rows(B) for a in row),dtype=np.int64).reshape(-1,2)
    data=data[np.argsort(data[:,0],kind='stable')]
    elig=np.r_[True,data[1:,1]>np.maximum.accumulate(data[:-1,1])]
    pts=data[elig]
    assert pts[-1,1]>=cut
    pts=pts[:np.searchsorted(pts[:,1],cut)+1]
    t0=np.r_[np.int64(0),pts[:-1,1]]
    print('certified points',len(data),'upper-envelope advances',len(pts),'ln tail slope in billionths',ceil(rate*10**9),'tail K',loss)
    # Exact Python integer arithmetic avoids overflow on large heights.
    print('slope table (linear exponent and additive bit cost)')
    for s in ('4.05445','4.05440','4.05435','4.05430','4.05425','4.05420','4.05415','4.05412','4.05405','4.05400','4.05395','4.05390','4.05385','4.05380','4.05375','4.05370','4.05365','4.05360'):
        r=F(s)
        if rate>r:continue
        # If t>=cut the intercept demanded is at most loss+(rate-r)*cut.
        k=max(ceil(loss+(rate-r)*cut),max((int(g)*r.denominator-r.numerator*int(t)+r.denominator-1)//r.denominator for (g,_),t in zip(pts,t0)))
        print(s,k)
    for label,j in [('natural',1<<24),('ratio',1<<25)]:
        # Ratio form has H<=2m on 1<=k/m<=2; pay one extra bit at n-selection.
        extra=int(label=='ratio')
        front=F(1); weakest=None
        for (g,e),t in zip(pts,t0):
            if e<j+extra:continue
            t=max(j,int(t)-extra)
            if int(g)*front.denominator>front.numerator*t:front=F(int(g),t);weakest=t
        tail=max(rate,rate+F(loss+extra*rate,cut-extra))
        ans=max(front,tail)
        print('optimal prefactor',label,'nu upper/1e9',ceil(ans*10**9),'finite worst at log2 denominator',weakest)
if __name__=='__main__':main()
