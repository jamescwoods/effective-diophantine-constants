"""Exact chamber for the suggested hundredth-grid four-endpoint example."""
from fractions import Fraction as F
from math import isqrt

def check():
    B=100
    weights=(41,61,41,41)
    left,right=F(300,61),F(5)
    assert [w*left//B for w in weights]==[2,3,2,2]
    assert [w*right//B for w in weights]==[2,3,2,2]
    assert left>4 and right==5
    content=(2*weights[0]+3*weights[1]+4*weights[3],
             2*weights[0]+2*weights[2]+weights[3],weights[1]+weights[2])
    assert content==(429,205,102)
    # On [left,5) the fractional-part slack is (s−4)−(1.84s−9).
    # Its infimum is taken at 5 from the left.
    assert 5-(F(sum(weights),B)-1)*right==F(4,5)
    assert F(3,7)<F(4,5)
    mass=1/left-1/right
    assert mass==F(1,300)
    # An actual prime in the predicted chamber.
    for n in range(1,100):
        for p in range(7,((B*n)//4)+1,2):
            if any(p%k==0 for k in range(2,isqrt(p)+1)):continue
            if left<=F(B*n,p)<right:
                assert sum((w*n)%p for w in weights)+3<(B*n)%p
                print('100-grid prime interval in s:',left,'<=s<',right,
                      'ideal mass',mass,'first example n,prime',n,p)
                return
    raise AssertionError('missing prime example')
if __name__=='__main__':check()

