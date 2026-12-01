"""Finite ordinary Laurent domain screen with bare endpoint factors. Discovery only."""
from itertools import combinations
from functools import reduce
from math import gcd, prod
import numpy as np
from scipy.optimize import linprog
PRIMES=(2,3,7)

def valuations(x):
    v=[]
    for p in PRIMES:
        power=0
        while x%p==0:
            power+=1
            x//=p
        v.append(power)
    return tuple(v) if x==1 else None

def determinant(rows):
    a,b,c=rows
    return sum(a[j]*(b[(j+1)%3]*c[(j+2)%3]-b[(j+2)%3]*c[(j+1)%3]) for j in range(3))

def slack(E):
    r=np.array([max(vals[j] for vals in map(valuations,E)) for j in range(3)])
    v=np.array(list(map(valuations,E))).T
    # r is each maximum, so the scaled content of (x-e) is exactly v_p(e).
    x=np.concatenate([a+(b-a)*(np.arange(15)+.459)/15 for a,b in zip(E,E[1:])])
    V=np.log(np.abs(x[:,None]-np.array(E)))
    mat=np.block([[V,-np.ones((len(x),1)),np.zeros((len(x),4))],[-v,np.zeros((3,1)),-np.eye(3),np.zeros((3,1))],[np.ones((1,4)),np.zeros((1,4)),-np.ones((1,1))],[-np.ones((1,4)),np.zeros((1,5))]])
    res=linprog([0]*4+[1,*np.log(PRIMES),1],A_ub=mat,b_ub=np.r_[np.log(x),-r,1,-1],bounds=[(0,None)]*4+[(None,None)]+[(0,None)]*3+[(1,None)])
    return float(res.fun)

def main():
    smooth=[i for i in range(1,3001) if valuations(i) is not None];hits=[]
    for i,a in enumerate(smooth):
        rest=[x for x in smooth[i+1:] if 20*x<=37*a]
        for b,c,d in combinations(rest,3):
            E=(a,b,c,d)
            if reduce(gcd,E)!=1:continue
            vs=list(map(valuations,E))
            D=determinant([[y-x for x,y in zip(q,z)] for q,z in zip(vs,vs[1:])])
            if abs(D)!=1:continue
            hits.append((slack(E),E))
    print('cap 3000 ratio <=37/20, primitive unimodular tuples',len(hits))
    print('Ten smallest sampled bare physical+arithmetic costs')
    for cost,E in sorted(hits)[:10]:print(E,format(cost,'.8f'))
    print('Proposed endpoint lists (scalar multiples displayed at primitive scale)')
    for E in [(54,56,63,64),(24,27,28,32),(48,49,54,56),(63,64,72,81),(72,81,84,96),(112,126,128,144),(126,128,144,147),(144,147,162,168),(162,168,189,192),(54,56,63,72)]:
        g=reduce(gcd,E); F=tuple(e//g for e in E);w={E:cost for cost,E in hits}
        print(E,F,('%.8f'%w[F]) if F in w else 'dependent/non-unimodular')
if __name__=='__main__':main()
