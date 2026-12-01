"""Verify exact Rank-4 rows for the selected rounded profiles."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, isqrt
import json
from bexact import rounded
def main():
    folder=Path(__file__).parent
    data=json.loads((folder/'bsearch_profile.json').read_text())
    B=data['B']
    weights=[F(a,B)*(1+F(1,4*B)) for a in data['w']]
    rounded(data['factors'],weights,'15-factor')
    # A literal prime from the predicted remote chamber, tested without
    # constructing a numerator of degree above 10^14.
    p=1009
    assert all(p%t for t in range(2,isqrt(p)+1))
    n=B*p-160
    exps=[ceil(n*w) if j<4 else 2*ceil(n*w/2) for j,w in enumerate(weights)]
    deg=sum((len(f)-1)*e for f,e in zip(data['factors'],exps))
    res=sum((len(f)-1)*(e%p) for f,e in zip(data['factors'],exps))
    cutoff=max(n,deg+3-n)
    assert res==189 and n%p==849 and res+3<n%p and p**4<=cutoff<p**5
    print('nonvacuous chamber n, p, residual degree, residue target, lcm valuation:',
          n,p,res,n%p,4)
    for filename,label in [('bsearch_cubic_best.json','cubic profile'),('bsearch_cubic_final.json','final cubic profile'),('bsearch_win.json','final quartic winner')]:
        if (folder/filename).exists():
            better=json.loads((folder/filename).read_text())
            B=better['B']; w=[F(a,B)*(1+F(1,4*B)) for a in better['w']]
            rounded(better['factors'],w,label)
            n=B*p-160
            ex=[ceil(t*n) if j<4 else 2*ceil(t*n/2) for j,t in enumerate(w)]
            rem=sum((len(f)-1)*(e%p) for f,e in zip(better['factors'],ex))
            deg=sum((len(f)-1)*e for f,e in zip(better['factors'],ex))
            assert rem+3<n%p and p**4<=max(n,deg+3-n)<p**5
            print('nonvacuous chamber n, p, residual degree, residue target, lcm valuation:',
                  n,p,rem,n%p,4)
    try:
        from effective_aligned import COEFF, WW
    except ImportError:
        return
    rounded(COEFF,WW,'14-factor')
if __name__=='__main__':main()
