"""Four moment effective compilation of Bondareva--Luchin--Salikhov 2020. Factor and weight convention uses z=x(d-x)."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod,ceil,floor,lcm,comb
import json,hashlib,sys
import sympy as s
from rational import log,ev,vp,L2,H2,pes,X
d=3315;h=Q(d,2);c=h*h
ends=[h,1755,1768,1785]
ratios=[Q(9,8),Q(64,63),Q(49,48)]
xends=[1560,1755,1768,1785]
assert ratios==[x/(d-x)/(y/(d-y)) for x,y in zip(map(Q,xends[1:]),map(Q,ends))]
pr=(2,3,5,7,13,17)
r=[max(vp(x,p) for a in xends for x in [a,d-a,d]) for p in pr]
u=[rp+vp(d,p) for rp,p in zip(r,pr)]
T=s.Rational(d*d,4)-X
data=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('candidate.json')).read_text())
base=[list(map(int,p)) for p,w in data['items']]
weights=[Q(w,data['scale']) for p,w in data['items']]
assert base[0]==[d*d,-4]
E=[a*(d-a) for a in ends];lo,hi=E[-1],E[0]
U_mat=s.Matrix([[vp(q.numerator,p)-vp(q.denominator,p) for p in (2,3,7)] for q in ratios])
assert abs(U_mat.det())==1
Tcost=sum(abs(x) for x in U_mat.inv())
def vvec(P):return [min(vp(a,p)+i*up for i,a in enumerate(P) if a) for p,up in zip(pr,u)]
Fs=[pes(p) for p in base];tot=sum(w*(len(f)-1) for w,f in zip(weights,base));assert 1<=tot<=Q(3,2)
fee=[max(Q(0),up-sum(w*vvec(f)[i] for w,f in zip(weights,base))) for i,up in enumerate(u)]
ar=sum(z*log(p)[1] for z,p in zip(fee,pr))
def isolate(P,left,right):
    Z=P.clear_denoms(convert=True)[1].primitive()[1]
    V=[Z,Z.diff()]
    while V[-1].degree()>0:
        f,g=V[-2:]; sign=-1 if g.LC()>0 or (f.degree()-g.degree()+1)%2==0 else 1
        T=sign*f.prem(g);assert not T.is_zero
        V.append(T.primitive()[1])
    chain=[[int(a) for a in row.all_coeffs()] for row in V]
    def var(x):
        a,b=Q(x).as_integer_ratio(); v=[]
        for row in chain:
            val=row[0];power=b
            for t in row[1:]:
                val=val*a+t*power;power*=b
            if val:v.append(1 if val>0 else -1)
        return sum(i!=j for i,j in zip(v,v[1:]))
    boxes=P.intervals(eps=s.Rational(1,10**30),inf=s.Rational(left),sup=s.Rational(right))
    n=var(left)-var(right)
    assert all(a==b or var(Q(a))-var(Q(b))==1 for (a,b),_ in boxes)
    assert all(mult==1 for _,mult in boxes)
    assert n==len(boxes)
    return [(Q(a),Q(b)) for (a,b),_ in boxes]
def arch():
    square=prod(Fs)
    assert square.sqf_part().degree()==square.degree()
    # Positivity of the transformed factors suffices even with conjugate roots.
    for f in Fs:
        q=f.degree()
        coeff=s.Poly(sum(f.nth(i)*(-d*d*X)**i*(1-X)**(2*(q-i)) for i in range(q+1)),X).all_coeffs()
        assert all(v>0 for v in coeff) or all(v<0 for v in coeff)
    sec=sum([w*square.exquo(f)*f.diff()*X for w,f in zip(weights,Fs)],0)-square
    boxes=isolate(sec,lo,hi)
    def upper(f,a,b):
        mid=(a+b)/2; return abs(ev(f,mid))+(b-a)*sum(j*abs(v)*max(abs(a),abs(b))**(j-1) for j,v in enumerate(f) if j)
    U=max(sum(w*log(upper(f,a,b))[1] for w,f in zip(weights,base))-log(a)[0] for a,b in boxes)
    R=Q(123677,100)
    R=Q(str(data.get('radius',R)))
    assert 0<R<d and R*R<d*(h-500)
    y=-R*(d+R)
    G=sum(w*log(abs(ev(f,y)))[1] for w,f in zip(weights,base))-log(-y)[0]
    costs=[1]*4+[2]*(len(base)-4)
    # uniform factors for ceilings and extra three moment insertions
    Cphys=log(2*(ends[-1]-ends[0])/lo)[1]+3*log(d*d-4*lo)[1]
    for f,cost in zip(base,costs):
        vals=[abs(ev(f,lo)),abs(ev(f,hi)),Q(1)]
        if len(f)>=3:
            for a,b in isolate(pes(f).diff(),lo,hi): vals.append(upper(f,a,b))
        Cphys+=cost*log(max(vals))[1]
    Ccoeff=sum(cost*log(max(1,abs(ev(f,y))))[1] for cost,f in zip(costs,base))+3*log((d+2*R)**2)[1]+log(2)[1]
    W=2*sum(cost*(len(f)-1) for cost,f in zip(costs,base))+6
    print('Sturm distinct physical stationary points',len(boxes),'roots in',[[floor(a),ceil(b)] for a,b in boxes])
    print('d',d,'contents',u,'fee',fee,'normalization bits per order <=',float(ar/L2),'Tcost',Tcost,'secular log upper U,G',ceil(U*10**9),ceil(G*10**9),'/1e9')
    return U,G,Cphys,Ccoeff,W
def rates():
    U,G,I,J,W=arch();output=[]
    mesh=dict(zip((Q(1,t) for t in (4000,5000,8000,10000,12500,16000,20000,24000)),(394,566,824,1081,1513,2054,2812,3729)))
    for delta in [Q('0.000000000000046'),Q('.0000000193378'),*mesh,Q('.0005'),Q('.00003'),Q('.000075')]:
        cn=1+delta+ar
        # Endpoint M=d*product(p^ceil(n fee)). Retain d and at most one p per fee.
        cd=(1+delta)*W+log(d)[1]+sum(log(p)[1] for p,e in zip(pr,fee) if e)+mesh.get(delta,max(11,Q('.94')**2/(4*delta)))
        if delta==Q('0.000000000000046'):
            assert 4330*L2>3000;cd=(1+delta)*W+log(d)[1]+sum(log(p)[1] for p,e in zip(pr,fee) if e)+2**4330
        a=G+cn;b=-U-cn;assert a>0 and b>0
        mu=a/b;K=ceil((H2+J+cd+a+mu*(I+cd+log(2*int(Tcost))[1]))/L2)
        # H<=3m near log_2(7). Stronger than constant ln(8/7)<1.
        nu=mu+(K+2*mu)/2**24
        if K.bit_length()>100:
            print('delta',delta,'mu <=',ceil(mu*10**9),'/1e9 K <= 2^',K.bit_length(),flush=True)
        else:print('delta',delta,'mu <=',ceil(mu*10**9),'/1e9 K',K,'homogeneous nu <=',ceil(nu*10**9),'/1e9',flush=True)
        output.append((mu,K,nu))
    return output
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def exact_row(coeff,n):
    rows=[]
    for x in ends:
        t=x-h;D=c-t*t
        # Primitive of D^{-v}, whose log term is A*log(x/(d-x)).
        lv=Q(1,d);rr=Q(0);a=coeff[n]*lv;rat=Q(0)
        for v in range(2,n+2):
            s=Q(2*v-3,2*(v-1)*c);rr=s*rr+t/(2*c*(v-1)*D**(v-1));lv*=s
            rat+=coeff[n+1-v]*rr;a+=coeff[n+1-v]*lv
        f=t
        for i in range(n+1,len(coeff)):
            g=i-n-1
            if g:f=(t*D**g+2*c*g*f)/(2*g+1)
            rat+=coeff[i]*f
        rows.append((2*a,2*rat))
    assert len({v[0] for v in rows})==1 and rows[0][1]==0
    return [rows[0][0]]+[y[1]-x[1] for x,y in zip(rows,rows[1:])]
def quadrature(n,ex,momentrows):
    import mpmath as mp
    with mp.workdps(max(700,100+max(abs(v.numerator).bit_length()//3 for row in momentrows for v in row))):
        rule=mp.calculus.quadrature.GaussLegendre(mp.mp)
        nodes,ws=zip(*rule.calc_nodes(7,mp.mp.prec+10)); worst=10000
        def rat(x):return mp.mpf(x.numerator)/x.denominator
        for m,(l,r) in enumerate(zip(ends,ends[1:])):
            v=[0]*4
            for box in range(5):
                half=rat((r-l)/Q(10));mid=rat(Q(l))+(2*box+1)*half
                for tt,ww in zip(nodes,ws):
                    x=mid+half*tt;z=x*(d-x)
                    b=2*half*ww*prod(ev(P,z)**p for P,p in zip(base,ex))/z**(n+1)
                    for j in range(4):v[j]+=b;b*=d*d-4*z
            for j,row in enumerate(momentrows):
                exact=rat(row[0])*mp.log(rat(ratios[m]))+rat(row[m+1])
                rel=abs(v[j]/exact-1); assert rel<mp.mpf('1e-105'), (m,j,mp.nstr(rel,8),mp.mp.dps)
                worst=min(worst,int(-mp.log10(rel)) if rel else 400)
        return worst
def audit():
    digest=hashlib.sha256()
    for n in range(1,9):
        ex=[ceil(w*n) if i<4 else 2*ceil(w*n/2) for i,w in enumerate(weights)]
        P=[1]
        for f,p in zip(base,ex):
            for _ in range(p):P=mul(P,f)
        N=lcm(*range(1,max(n,2*(len(P)-1-n)+5)+1))
        Z=d*prod(p**ceil(n*e) for p,e in zip(pr,fee))*N
        rows=[]
        for j in range(4):
            row=exact_row(P,n);rows.append(row)
            assert all((Z*v).denominator==1 for v in row)
            P=mul(P,[d*d,-4])
        assert s.Matrix(rows).det()!=0
        for row in rows:
            for v in row:digest.update(f'{v.numerator}/{v.denominator};'.encode('ascii'))
        print(n,'exact cleared rank four','quadrature digits',quadrature(n,ex,rows) if n<=2 else '-',flush=True)
    print('fraction sha256',digest.hexdigest())
if __name__=='__main__':
    rows=rates()
    if len(sys.argv)==1:
        assert rows[0][0]<Q('32.343272197') and rows[0][1]<2**4336
        assert rows[1][0]<Q('32.343274273') and rows[1][1]<=549601367
        assert any(mu<Q('32.370127906') and K<=115686 for mu,K,nu in rows)
        assert any(mu<Q('32.354009292') and K<=148687 for mu,K,nu in rows)
        assert min(nu for _,_,nu in rows)<Q('32.361637622')
    audit()
