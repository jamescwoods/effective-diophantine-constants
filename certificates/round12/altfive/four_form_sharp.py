"""Optional extra factors on the four-log integral."""
from fractions import Fraction as F
from math import prod
import sympy as sy
import four_form as a
COEFF=[[-36, 1], [-40, 1], [-45, 1], [-48, 1], [-75, 2], [1740, -84, 1], [-140, 3], [8880, -424, 5], [7020, -337, 4], [19440, -930, 11], [59940, -2871, 34], [19200, -925, 11], [49680, -2373, 28], [124416, -5976, 71]]
WNUM=[43146692917, 57974891460, 37791104900, 33756558715, 1882178176, 2227441182, 4737365, 2276047, 90945791, 23407999, 466492, 1164241, 222206, 34485]
if __name__=='__main__':
    a.COEFF=COEFF;a.W=[F(t,10**11) for t in WNUM];a.R=F(52266,1000)
    a.P=[sy.Poly(sum(c*a.x**i for i,c in enumerate(z)),a.x,domain='QQ') for z in COEFF]
    a.B=sum(p.degree() for p in a.P)
    a.profile();a.replay()
