# Round 12, Laurent integrals on (2,5)-smooth endpoint triples: all-size classification.  My own code.
from math import gcd, lcm, isqrt, log, sqrt
from fractions import Fraction as Fr
import numpy as np, mpmath as mp
mp.mp.dps = 60
BOUND = 2*5**100
smooth = sorted(2**i*5**j for j in range(102) for i in range(240) if 2**i*5**j <= BOUND)
print('%d (2,5)-smooth integers up to 2*5^100' % len(smooth))
def gap_ok(a, c):                 # sqrt(c) - sqrt(a) <= 1.3  <=>  c <= a + 2.6 sqrt(a) + 1.69  (exact integer test)
    # 100c - 100a - 169 <= 260 sqrt(a)
    lhs = 100*c - 100*a - 169
    return lhs <= 0 or lhs*lhs <= 260*260*a
def indep(a, b, c):
    def e(n):
        i = j = 0
        while n % 2 == 0: n //= 2; i += 1
        while n % 5 == 0: n //= 5; j += 1
        return i, j
    ea, eb, ec = e(a), e(b), e(c)
    return (eb[0] - ea[0])*(ec[1] - eb[1]) - (eb[1] - ea[1])*(ec[0] - eb[0]) != 0
close = []
for i, a in enumerate(smooth):
    k = i + 2
    while k < len(smooth) and gap_ok(a, smooth[k]):
        for m in range(i + 1, k):
            if gcd(gcd(a, smooth[m]), smooth[k]) == 1: close.append((a, smooth[m], smooth[k]))
        k += 1
print('primitive smooth triples with sqrt(c) - sqrt(a) <= 1.3: %d (claimed nine): %s' % (len(close), close))
def recip(tr):
    L = lcm(*tr); return tuple(sorted(L//x for x in tr))
allor = sorted(set(close) | {recip(t) for t in close})
keep = [t for t in allor if indep(*t)]
print('with reciprocals: %d oriented triples; rank-one (dependent) rows removed: %s' % (len(allor), [t for t in allor if not indep(*t)]))
taus = np.linspace(0, 2, 20001)
def gfun(tr, tau):
    a, b, c = tr; L = lcm(a, b, c); A = (c - a)/4; H = (sqrt(a) + sqrt(c))**2/4; t = L/(a*c)
    return np.maximum(tau*log(A) - log(H), tau*log(t*A) - (tau - 1)*log(t*H))
exc = []
for tr in keep:
    m = float(gfun(tr, taus).min())
    if m <= -0.914: exc.append((tr, round(m, 4)))
print('oriented triples whose bound (1)/s dips to -0.914 or below on d/s in [0,2]: %s (claimed exactly (2,4,5),(4,5,8),(4,5,10),(5,8,10))' % exc)
print('   smallest value among the others: %.4f (must exceed -0.914 so that psi(s) > .921 s gives growth e^{.007 s})' % min(float(gfun(tr, taus).min()) for tr in keep if tr not in [e[0] for e in exc]))
# generic claim: if both orientations have sqrt gap > 1.3 then A^2/H = (sqrt c - sqrt a)^2/4 > 169/400 and log T > -.914 s
print('   log(169/400) = %.5f > -0.914 - check: %s' % (log(169/400), log(169/400) > -0.914))
# psi(n) > .921 n for n >= 2^20: coefficient log2/2 + log3/3 + log5/5 - log30/30 and the error 5(2 + log n)/n
coef = log(2)/2 + log(3)/3 + log(5)/5 - log(30)/30
print('   Chebyshev-type coefficient %.6f (claimed > .92129); at n = 2^20: %.6f (claimed > .921)' % (coef, coef - 5*(2 + log(2**20))/2**20))
f30 = [t - t//2 - t//3 - t//5 + t//30 for t in range(30)]
print('   f(t) = [t]-[t/2]-[t/3]-[t/5]+[t/30] on 0..29 takes values %s' % sorted(set(f30)))
# the four sample triples of the table
taub = np.linspace(0, 6, 60001)
for tr, split, bound in (((25, 32, 40), 1.936, -.911), ((125, 128, 160), 1.955, -.717), ((100, 125, 128), 2.047, -.751), ((16, 25, 32), 2.142, -.182)):
    g = gfun(tr, taub); i = int(np.argmin(g))
    print('   %s: min over all d/n of the bound = %.5f at d/n = %.3f (claimed > %.3f, split %.3f); cleared with .921: %.3f' % (tr, g[i], taub[i], bound, split, g[i] + .921))
# exponent floors for the two exceptional reciprocal pairs
hs = np.linspace(1.0, 2.0, 100001)
Fh = hs*np.log(hs) - np.where(hs > 1, (hs - 1)*np.log(np.maximum(hs - 1, 1e-300)), 0)
for tr, nu, claim in (((2, 4, 5), 10.1, 2.14193), ((4, 5, 10), 10.1, .01399), ((4, 5, 8), 6.14, .35187), ((5, 8, 10), 6.14, .0065)):
    a, b, c = tr; L = lcm(a, b, c); A = (c - a)/4; H = (sqrt(a) + sqrt(c))**2/4; t = L/(a*c)
    f = np.maximum(hs*log(A) - log(H), hs*log(A/H) + log(t*H))
    val = (1 + nu)*.921 + Fh + (1 - 1/hs)*log(L) + nu*f - .00002
    # largest nu with positive minimum
    lo, hi = 0.0, 60.0
    for _ in range(50):
        mid = (lo + hi)/2
        if ((1 + mid)*.921 + Fh + (1 - 1/hs)*log(L) + mid*f - .00002).min() > 0: lo = mid
        else: hi = mid
    print('   %s: at nu = %.2f the minimum over h in [1,2] is %.5f (claimed margin > %.5f); the bound stays positive up to nu = %.3f' % (tr, nu, val.min(), claim, lo))
