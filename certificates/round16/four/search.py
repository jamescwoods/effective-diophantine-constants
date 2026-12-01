"""Column generation, numerical discovery only. Directed certificates are checked separately."""
import json, itertools, math, os, subprocess, sys
from pathlib import Path
from functools import reduce
import numpy as np
from scipy.optimize import linprog,brentq
from math import log,gcd
def vp(x,p):
    if not x:return 300
    r=0
    while x%p==0:x//=p;r+=1
    return r
def run(ends,cap,degree,rounds,tag):
    pp=[p for p in [2,3,5,7] if any(x%p==0 for x in ends)]; rr=[max(vp(x,p) for x in ends) for p in pp]
    l,h=ends[0],ends[-1];R=(l+h)/2;ps=[(-x,1) for x in ends]
    if len(ends)==5 or os.getenv('START_PROFILE'):
        f=Path(os.getenv('START_PROFILE',str(Path(__file__).with_name('five_seed.json'))))
        ps=[tuple(row[0]) for row in json.loads(f.read_text())['items']]
    poles=[np.sort(np.roots(a[::-1]).real) for a in ps]
    vc=lambda a,p,r:min([vp(y,p)+j*r for j,y in enumerate(a) if y])
    flags=np.linspace(l,h,1203)[1:-1]+.00000031
    current=150; tol=1.e-5; out=Path(__file__).with_name(tag+'.json')
    for it in range(rounds):
        d=np.array(list(map(lambda p:len(p)-1,ps)))
        k=len(ps);s=len(pp);v=np.array([[vc(a,p,r) for a in ps] for p,r in zip(pp,rr)])
        for step in range(12):
            C=np.array([log(abs(np.polynomial.polynomial.polyval(-R,p))) for p in ps])
            M=np.array([np.log(np.maximum(1.e-20, abs(np.polynomial.polynomial.polyval(flags,p)))) for p in ps]).T
            A=np.block([[M,-np.ones((len(flags),1)),np.zeros((len(flags),s+1))],[-v,np.zeros((s,1)),-np.eye(s),np.zeros((s,1))],[d[None,:],np.zeros((1,s+1)),-np.ones((1,1))],[-d[None,:],np.zeros((1,s+2))]])
            res=linprog(np.r_[C/current,1,(1+1/current)*np.log(pp),1+1/current],A_ub=A,b_ub=np.r_[np.log(flags),-np.array(rr),1,-1],bounds=[(1e-9 if i<len(ends) else 0,None) for i in range(k)]+[(None,None)]+[(0,None)]*s+[(1,None)])
            if not res.success:raise RuntimeError(res.message)
            w=res.x[:k]; U=res.x[k];c=res.x[-1]+np.log(pp)@res.x[k+1:-1];G=C@w-log(R);obj=U+c
            active=w>1e-8
            z=np.concatenate([zr for yes,zr in zip(active,poles) if yes]); co=np.concatenate([np.repeat(ww,len(zr)) for yes,ww,zr in zip(active,w,poles) if yes]);order=np.argsort(z);z=z[order];co=co[order]
            der=lambda x: x*np.sum(co/(x-z))-1
            ext=np.array([brentq(der,aa+(bb-aa)*1e-11,bb-(bb-aa)*1e-11) for aa,bb in zip(z,z[1:]) if bb-aa>1e-8])
            R1=-brentq(der,-1e9,-1e-10) if co.sum()>1.000001 else R
            EE=(G+c)/(-obj) if obj<0 else 1e3+obj
            act= len(ext) and (np.max(np.log(np.abs(ext[:,None]-z))@co-np.log(ext))-U)
            if abs(R/R1-1)<1e-6 and act<1e-6 and ((EE<1e3 and abs(current/EE-1)<1e-6) or EE>=1e3):break
            if step==11:break
            R=R1;flags=np.r_[flags,ext]
            if 5<EE<1e3:current=EE
        print('iteration',it,'score',EE,'physical+clear',U+c,'physical,clear,coefficient',U,c,G,'active',sum(active),flush=True)
        data=dict(ends=list(ends),R=R,scale=10**9,items=[[list(p),int(math.ceil(ww*10**9))]for p,ww in zip(ps,w) if ww>1.e-8])
        out.write_text(json.dumps(data,indent=1))
        dual=-res.ineqlin.marginals; used=np.flatnonzero(dual[:len(flags)]>1e-7); used=used[np.argsort(flags[used])]
        print('pivots',len(used),np.round(flags[used],6),flush=True)
        lam=dual[len(flags):len(flags)+s];dc=dual[-2]-dual[-1]; hdr=f'{s} {len(used)} {l} {h} {R} {current} {dc}\n'
        hdr+=''.join(f'{p} {r} {v0}\n' for p,r,v0 in zip(pp,rr,lam))
        hdr+=''.join(f'{flags[i]} {dual[i]}\n' for i in used)
        ans=subprocess.check_output([os.getenv('COLUMNS','/tmp/r16cols'),str(cap),str(degree)],input=hdr,text=True).splitlines()
        new=[tuple(int(v) for v in line.split()[1:]) for line in ans[1:]]
        new=[p for p in new if p not in ps]
        print('candidates',ans[0],'new',len(new),flush=True)
        if not new:break
        ps+=new[:18];poles+= [np.sort(np.roots(p[::-1]).real) for p in new[:18]]
if __name__=='__main__':run(tuple(map(int,sys.argv[1].split(','))),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5])
