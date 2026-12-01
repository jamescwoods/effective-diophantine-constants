"""Exact normalized Frobenius-chamber diagnostic, finite S, no PNT estimates."""
from fractions import Fraction as F
from pathlib import Path
from math import floor,ceil
import json
P=Path(__file__).resolve().parent
def chambers(d,cutoff=50):
    weights=[(F(w,d['scale']),len(p)-1) for p,w in d['items']]
    params=[(w,dd,F(-1,2) if i==0 else F(0)) for i,(w,dd) in enumerate(weights)]+[(F(1),-1,F(0))]
    slope=sum(w*j for w,j,b in params)
    assert slope>=0
    pts=set([F(0),F(cutoff)])
    for w,j,b in params:
        for k in range(ceil(b),floor(w*cutoff+b)+1):pts.add((k-b)/w)
    pts=sorted(pts)
    out=[]
    for a,b in zip(pts,pts[1:]):
        gap=sum(((w*a+offset)%1)*dd for w,dd,offset in params)
        if gap>=0:continue
        stop=min(b,a-gap/slope) if slope else b
        assert a>0 and stop>a
        if out and out[-1][1]==a:out[-1]=(out[-1][0],stop)
        else:out.append((a,stop))
    return out
def main():
    rows=json.loads((P/'screened.json').read_text())+[dict(json.loads((P/'candidate.json').read_text()),center='reflected',family='winner')]
    for d in rows:
        boxes=chambers(d,50)
        b=sum(1/a-1/z for a,z in boxes)
        print(d['center'],d['family'],'open components up to 50',len(boxes),'first',boxes[:1],'deleted normalized interval mass <=',ceil(10**8*b),'/1e8 plus tail 1/50')
if __name__=='__main__':main()
