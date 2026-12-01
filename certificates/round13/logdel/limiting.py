"""Accelerated lower sum for the large-height S=70 exponent."""
from fractions import Fraction as F
from math import floor,ceil
import prime_forms as Q
import interval_arithmetic as I
def mass(B):
    ch=Q.chambers(B); J=2**13; T=2**60;unit=10**24
    total=0
    for l,r in ch:
        assert l>=F(B,B+1)
        for z in range(J):
            total+=floor(unit*(1/(B*z+l)-1/(B*z+r)))
        # Compare the decreasing minorant (r-l)/(Bh+r)^2 with its integral.
        total+=floor(unit*(r-l)/B*(1/(B*J+r)-1/(B*T+r)))
    return F(total,unit)
def main():
    eps=F(246,10**14);N0=2**216
    # N/(BT) >=2^150 for the tested B. All x>=2^150>e^100.
    assert 150*I.LOGLN2>100 and F('2.45299e-12')+F('1.4262')/(2**75)<eps
    q=F(1,3);log2lo=sum(2*q**(2*i+1)/(2*i+1) for i in range(48))
    for B in (23,25,27):
        s=mass(B);ch=Q.chambers(B);T=2**60
        assert B*T<=2**66
        # For z=0, pay reciprocal endpoint sum exactly. For z>=1,
        # 1/(Bz+l)+1/(Bz+r)<=2/(Bz); H_(T-1)<=1+log T.
        ero=eps*(sum(1/l+1/r for l,r in ch)+F(2*len(ch),B)*(1+60*I.ULOG2))
        save=s-ero
        c,V,U=Q.rates(B)
        # Redo the paired Cauchy bound very close to the optimal radius.
        R={23:F('24.363899'),25:F('24.429528'),27:F('24.485727')}[B]
        a=(B-1)//2;b=B-a
        z=(35+R)**2
        V=I.dot_log([F(a,B),F(b,B),F(b,B)],[z,z-25,z-49])[1]-I.log2_bounds(R*(70+R))[0]
        assert R**2<28*70 and (35+R)**4<2**24
        # Strictly no need to charge individual endpoints, but doing so
        # costs <2^-130 per N. The ten exceptional integers are included.
        per=F((len(ch)*T+10)*218+9,N0)
        C=c+((1+eps)*F(B+1,B)-save+per)/log2lo
        h=-U-C;G=V+C;nu=G/h;K=ceil(25+G*(N0+2*B)+18*nu)
        print(B,'mass/nats lower 1e12',floor(save*10**12),'full-form nu 1e12',ceil(nu*10**12),'loss bits length',K.bit_length())
        assert K<2**220
        if B==27:assert nu<F('4.05293149')
if __name__=='__main__':main()

def base_comparison():
    """Bracket the optimal limiting score for the 13 indicated odd profiles."""
    J=1024; mesh=10**24; windows=[]
    import decimal
    for B in range(15,40,2):
        a=(B-1)//2; b=B-a
        I.set_profile([((1,0),a),((1,-25),b),((1,-49),b)],B,F(24))
        P=I.stationary([a,b,b],B); st=I.sturm(P)
        physical=[];coef=()
        for left,right in [(0,25),(25,49),(1225,10000)]:
            l=F(left);r=F(right);sig=I.signat(P,l)
            assert I.variations(st,l)-I.variations(st,r)==1
            for _ in range(64):
                m=(l+r)/2
                if I.signat(P,m)==sig:l=m
                else:r=m
            if right<10000:
                physical.append(I.logprofile(l,r))
            else:
                coef=(I.dot_log(I.W,[l,l-25,l-49])[0]-I.log2_bounds(r-1225)[1], I.dot_log(I.W,[r,r-25,r-49])[1]-I.log2_bounds(l-1225)[0])
                # X=sqrt(t)-35 lies in the admissible paired-Cauchy range R^2<28*70.
                assert 35**2<l<r<79**2 and 44**2<28*70
        U,V=map(max,zip(*physical))
        ch=Q.chambers(B);L=0;U0=0
        for l,r in ch:
            part=sum(floor(mesh*(1/(B*z+l)-1/(B*z+r))) for z in range(J))
            L+=part+floor(mesh*(r-l)/(B*(B*J+r)))
            U0+=part+J+ceil(mesh*(r-l)/(B*(B*(J-1)+l)))
        ml,mu=F(L,mesh),F(U0,mesh);c=F(4*B-7*b,B)
        Cl=c+(F(B+1,B)-mu)/I.ULOG2
        Cu=c+(F(B+1,B)-ml)/I.LOGLN2
        lower=(coef[0]+Cl)/(-U-Cl);upper=(coef[1]+Cu)/(-V-Cu)
        assert 0<lower<upper
        low,up=floor(lower*10**7),ceil(upper*10**7)
        windows.append((B,low,up))
    winner=[r for r in windows if r[0]==27][0]
    assert all(winner[2]<w[1] for w in windows if w!=winner)
    print('limiting model scoring intervals [B; lower,upper in 1e-7]',windows)
if __name__=='__main__':base_comparison()
