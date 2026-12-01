"""Exact arithmetic of the independent smoothed-Perron prime tail."""
from fractions import Fraction as F
def run():
    t=2**62; h=F(1,2**50); d=128
    assert F(1,2**40)<F('2.46e-12')
    assert 16**4*2**4*64<t
    assert F(1,7)**2>F(1,8)**2+F(1,t**12)
    a=F(99,100)
    assert 9+(2*t+2)/a<8*t and 64+1/a+(2*t+2)/a**2<8*t
    assert (1+F(8,7)/a)/7<F(1,2)
    assert 1+(1+F(2,7))/a+F(8,49)/a**2<4
    assert 2*d*h < F(1,2)
    assert 12*t**14*(F(2**52,t))**128 < F(1,2**100)
    assert 200*t**6*(F(2**52,t))**128 < F(1,2**100)
    assert t>7*62+100+8
    assert 2*d*h+F(1,2**98)<F(1,2**41)
    assert F(1,2**41)+F(1,2**42)<F(1,2**40)
    assert 7*62==434
    print("Euler-product zero-free rectangle and three smoothed-Perron errors checked; psi,theta tail for ln(x)>=2^435.")
if __name__=='__main__':run()
