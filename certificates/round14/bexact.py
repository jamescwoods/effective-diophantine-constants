"""Exact four-moment coefficient audit.  Requires Python >=3.9 and mpmath."""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd, lcm, prod, isqrt
import mpmath as mp

END = (36,40,45,48)
SAMPLE = ((41,61,41,41),100)
def vp(x,p):
    if x==0:
        return float('inf')
    r=0
    while x%p==0:
        r+=1
        x//=p
    return r

def factor_v(poly,p,r):
    return min(vp(c,p)+r*i for i,c in enumerate(poly))

def multiply(poly,low):
    out=[0]*(len(poly)+len(low)-1)
    for i,c in enumerate(low):
        for j,a in enumerate(poly):
            out[i+j]+=c*a
    return out

def at(poly,x):
    y=0
    for c in reversed(poly):
        y=x*y+c
    return y

def primes(n):
    sieve=bytearray([1])*(n+1)
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p]=bytes(1+(n-p*p)//p)
    return [p for p in range(2,n+1) if sieve[p]]

def det4(rows):
    rows=[list(map(Q,r)) for r in rows]
    out=Q(1)
    for i in range(4):
        t=next((j for j in range(i,4) if rows[j][i]),None)
        if t is None:
            return 0
        if t!=i:
            rows[i],rows[t]=rows[t],rows[i]
            out=-out
        a=rows[i][i]
        out*=a
        for j in range(i+1,4):
            m=rows[j][i]/a
            rows[j]=[x-m*y for x,y in zip(rows[j],rows[i])]
    return out

def ordinary_rows(N,h,L):
    result=[]
    for j in range(4):
        v=h-j
        numerator=[(c*(L//(i-v)) if i!=v else 0)
                   for i,c in enumerate(N)]
        assert all(L%(i-v)==0 for i in range(len(N)) if i!=v)
        vals=[Q(at(numerator,x),L)*Q(x)**(-v) for x in END]
        A=0 if v<0 or v>=len(N) else N[v]
        result.append([Q(A)]+[w-z for z,w in zip(vals,vals[1:])])
    return result

def quadrature(rows,factors,h,panels=4,nodes=96):
    # Use midpoint normalization to avoid absolute-error termination when the
    # true moment is extraordinarily small. Every interior interval has fixed sign.
    with mp.workdps(140):
        pts,weights=gauss(nodes)
        out=[]
        for k,(lo,hi) in enumerate(zip(END,END[1:])):
            vals=[mp.mpf('0')]*4
            for panel in range(panels):
                step=mp.mpf(hi-lo)/(2*panels)
                mid=lo+(2*panel+1)*step
                for u,w in zip(pts,weights):
                    x=mid+step*u
                    val=step*w * x**(-h-1)
                    for poly,power in factors:
                        val*=at(poly,x)**power
                    for j in range(4):
                        vals[j]+=val
                        val*=x
            for j,(A,*b) in enumerate(rows):
                exact=b[k]
                # Guard against all cancellation in A log(x1/x0)+r, by
                # increasing precision based on measured condition of this audit.
                extra=int(max(0, mp.log10(max(1,abs(int(A)),abs(exact.numerator)//exact.denominator)/abs(vals[j]))))
                with mp.workdps(160+extra):
                    am=mp.mpf(A.numerator)/A.denominator
                    value=am*mp.log(mp.mpf(hi)/lo)+mp.mpf(exact.numerator)/exact.denominator
                    err=abs((value-vals[j])/value)
                    assert err<mp.mpf('1e-103'),(k,j,mp.nstr(err,5))
                    out.append(139 if not err else min(139,int(-mp.log10(err))))
    return min(out)

_GL={}
def gauss(nodes):
    if nodes not in _GL:
        v,w=mp.gauss_quadrature(nodes,'legendre')
        _GL[nodes]=list(v),list(w)
    return _GL[nodes]

def certificate_rows(den,factors,qcheck=True):
    N=[1]
    for fac,count in factors:
        for _ in range(count):
            N=multiply(N,fac)
    h=den
    top=max(h,len(N)+2-h)
    L=lcm(*range(1,top+1))
    M=prod(p**max(0,r*h-sum(w*factor_v(P,p,r) for P,w in factors))
           for p,r in [(2,4),(3,2),(5,1)])
    rem=[p for p in primes(top) if p>5
         and sum((len(P)-1)*(w%p) for P,w in factors)+3 < h%p]
    assert all(all(N[i]%p==0 for j in range(4)
                 for i in range((h-j)%p,len(N),p)) for p in rem)
    G=prod(rem)
    rows=ordinary_rows(N,h,L)
    assert det4(rows)!=0
    assert all((a*(M*L//G)).denominator==1 for row in rows for a in row)
    digits=quadrature(rows,factors,h,panels=max(4,(len(N)+99)//100)) if qcheck else '--'
    return rows,(top,len(rem),sum(p*p<=top for p in rem),digits)

def put_digest(digest,rows):
    for row in rows:
        for a in row:
            digest.update((hex(a.numerator)+'/'+hex(a.denominator)+'\n').encode())

def run(profile=SAMPLE,aux=(),indices=range(1,9),qcheck=True):
    weights,B=profile
    coeff=[(-x,1) for x in END]+[tuple(P) for P,_ in aux]
    counts=list(weights)+[w for _,w in aux]
    assert sum((len(poly)-1)*w for poly,w in zip(coeff,counts))>=B
    digest=sha256()
    print('profile',weights,B,'aux',aux)
    for n in indices:
        rows,(top,removed,squared,digits)=certificate_rows(B*n,[(P,w*n) for P,w in zip(coeff,counts)],qcheck and n<=2)
        put_digest(digest,rows)
        print(n,'lcm cutoff',top,'deleted',removed,'square-present',squared,
              'quad rel digits capped 139',digits)
    print('rational row SHA256',digest.hexdigest())

def rounded(polys,weights,label):
    def ceil(x): return -(-x.numerator//x.denominator)
    print('rounded',label)
    digest=sha256()
    for n in range(1,9):
        powers=[ceil(w*n) if i<4 else 2*ceil(w*n/2) for i,w in enumerate(weights)]
        rows,data=certificate_rows(n,list(zip(polys,powers)),n<=2)
        put_digest(digest,rows)
        print('n',n,'powers',*powers,'| cutoff,removed,square-present,quad-digits',*data)
    print('rational row SHA256',digest.hexdigest())

def edge_cases():
    """One deletion with p²|L and one false deletion if the +3 is dropped."""
    run(((3,3,7,7),11),indices=(5,),qcheck=False)
    ws,B,n,p=(1,1,1,6),5,2,11
    N=[1]
    for a,w in zip(END,ws):
        for _ in range(n*w):
            N=multiply(N,(-a,1))
    h=B*n
    T=max(h,len(N)+2-h)
    L=lcm(*range(1,T+1))
    v=sum(n*w%p for w in ws)
    assert v<h%p<=v+3
    r=ordinary_rows(N,h,L)[3][1]
    assert r==Q(2408374191942320459902287872,433125) and vp(r.denominator,p)==vp(L,p)==1
    print('omitting the +3: false deletion',p,'at moment 3, residual sum',v,'target',h%p)
if __name__=='__main__':
    run()
    edge_cases()
