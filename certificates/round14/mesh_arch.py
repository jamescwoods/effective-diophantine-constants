"""Exact standalone replay of both archimedean constants in each practical join."""
from fractions import Fraction as F
from math import ceil
import asearch_interval as I

def run():
    targets={23:(3861990342,6747960156),25:(3872157076,6727518098),27:(3880800484,6710100019)}
    for B in targets:
        a=(B-1)//2;b=(B+1)//2
        R=F({23:'24.364',25:'24.43',27:'24.486'}[B])
        W=[a,b,b]
        I.set_profile([((1,0),a),((1,-25),b),((1,-49),b)],B,R)
        pol=I.stationary(W,B); ch=I.sturm(pol)
        assert len(pol)==4
        queue=[]
        for x,y in ((0,25),(25,49),(1225,5000)):
            l,r=F(x),F(y)
            assert I.variations(ch,l)-I.variations(ch,r)==1
            o=I.signat(pol,l)
            for _ in range(90):
                m=(l+r)/2
                if I.signat(pol,m)==o:l=m
                else:r=m
            queue.append((l,r))
        U=max(I.logprofile(l,r)[1] for l,r in queue[:2])
        t=(35+R)**2
        V=I.dot_log((F(a,B),F(b,B),F(b,B)),(t,t-25,t-49))[1]-I.log2_bounds(R*(70+R))[0]
        assert R**2<70*28 and (35+R)**4<2**24 and 5*49**2<2**14
        out=-ceil(10**9*U),ceil(10**9*V)
        needed=targets[B]
        print('B',B,'rigorous U lower magnitude,V upper 1e9',out,'table',needed)
        assert out[0]>=needed[0] and out[1]<=needed[1]
if __name__=='__main__':run()
