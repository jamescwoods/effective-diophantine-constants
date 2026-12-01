"""Factor primitive integer columns and collect like roots before Sturm verification."""
import json,sys
from pathlib import Path
import sympy as S
from collections import Counter
p=Path(__file__).resolve().parent
data=json.loads((p/sys.argv[1]).read_text())
acc=Counter()
for ar,w in data['items']:
 f=S.Poly(ar[::-1],S.Symbol('x'))
 a,fac=S.factor_list(f);assert a==1
 for q,n in fac:acc[tuple(map(int,q.all_coeffs()[::-1]))]+=n*w
roots=[(-c,1) for c in data['ends']]
for key in acc:
 if key not in roots:roots.append(key)
data['items']=[[z,acc[z]] for z in roots]
(p/sys.argv[2]).write_text(json.dumps(data,indent=1)+'\n')
