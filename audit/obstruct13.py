# Round 13 component 4: obstruction results, my own arithmetic.
import json, sys, numpy as np, mpmath as mp
from fractions import Fraction as Fr
from math import comb, log, lcm, gcd
zipdir = sys.argv[1]
mp.mp.dps = 40
# ---------- (a) all-degree 4.097 full-lcm obstruction: replay of the archived dual witness in floating point
data = json.load(open(zipdir + '/logalt/floor_sharp.json'))
N = data['N']; S = data['den']; mu = 4.097
x = np.array([(2*i + 1)/N - 1 for i, w in data['sigma']]); w = np.array([w_ for i, w_ in data['sigma']], dtype=float)/S
assert abs(w.sum() - 1) < 1e-12 and (w >= 0).all()
rad = 1.0/N
def pot(l, u):
    dist = np.maximum(0, np.maximum(l - x, x - u)); v = np.maximum(dist, rad)
    return float(np.sum(w*np.log((v + np.sqrt(v*v - rad*rad))/2)))
g = lambda l: (2/3)*log((49 + l)/48)
levels = [(7, 1), (7, 2), (5, 1), (5, 2), (2, 1), (2, 2), (2, 3), (2, 4), (3, 1)]
eta = [e/S for e in data['eta']]
def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def content(coeff, p, h):
    d = len(coeff) - 1
    beta = [sum(coeff[d - j]*comb(j, i)*(-49)**(j - i) for j in range(i, d + 1)) for i in range(d + 1)]   # Taylor coefficients at -49
    return min(vp(z, p) + i*h for i, z in enumerate(beta) if z)
libs = []; tot = 0
for coeff, lam in data['lam']:
    roots = [float(r.real) for r in np.roots(coeff)]
    assert all(abs(complex(r).imag) < 1e-9 for r in np.roots(coeff)) and all(-1 - 1e-12 <= r <= 1 + 1e-12 for r in roots)
    libs.append((coeff, lam/S, roots, [content(coeff, p, h) for p, h in levels])); tot += (len(coeff) - 1)*lam/S
assert tot <= 1 + mu
def residual(l, u):
    r = mu*pot(l, u) + g(l)
    for coeff, lam, roots, _ in libs:
        r -= lam*(log(abs(coeff[0])) + sum(log(max(abs(l - q), abs(u - q))) for q in roots))
    return r
Bres = min(residual(-1 + 2*k/N, -1 + 2*(k + 1)/N) for k in range(N))
Bpoly = []
for coeff, lam, roots, cont in libs:
    q = sum(mu*pot(r, r) + g(r) for r in roots) + (1 + mu)*log(abs(coeff[0])) - sum(e*t*log(p) for e, t, (p, h) in zip(eta, cont, levels))
    Bpoly.append(q/(len(coeff) - 1))
beta = min(Bres, min(Bpoly))
Gam = float(np.sum(w*np.log(49 + x + rad))); Z = sum(e*h*log(p) for e, (p, h) in zip(eta, levels))
print('4.097 obstruction, dual witness replay: beta = %.9f (bins %.9f, test polynomials %.9f), Gamma <= %.9f, Z >= %.9f' % (beta, Bres, min(Bpoly), Gam, Z))
def f(d):
    v = (1 + mu)*max(1, 2*d - 2) + log(48) + d*log(d) - ((d - 1)*log(d - 1) if d > 1 else 0) - max(0, 2*d/3 - 1)*log(50/48) + d*beta + (d - 1)*(Z - mu*Gam)
    return v
print('   margins at d = 1, 3/2, 3: %.8f, %.8f, %.8f (claimed > 4.28970473, > 0.00074421, > 0.47449814)' % (f(1), f(1.5), f(3)))
ds = np.linspace(1.0001, 3, 4001)
print('   minimum of the lower bound over a 4001-point grid of d in (1,3]: %.8f at d = %.4f ; second differences negative on both pieces: %s' %
      (min(f(d) for d in ds), ds[int(np.argmin([f(d) for d in ds]))], all(f(d - 1e-3) + f(d + 1e-3) - 2*f(d) < 0 for d in list(np.linspace(1.01, 1.49, 25)) + list(np.linspace(1.51, 2.99, 60)))))
print('   outside (1,3): d<=1 gives L+U >= 1 + log 48 - log 100 = %.5f ; d>=3 gives >= 4 + 3 log(49/4) - log 1225 = %.5f' % (1 + log(48) - log(100), 4 + 3*log(49/4) - log(1225)))
# ---------- (b) the [1,3] Laurent floor
eps = mp.mpf(10)**-6; D = mp.mpf(2)**46
def budget(mu_, al):
    H = 0 if al in (0, 1) else -(al*mp.log(al) + (1 - al)*mp.log(1 - al))
    return (1 + mu_)*(1 - eps)*max(al, 1 - al) + H + al*(1 - al)*mp.log(3) - mu_*(mp.log(2) + 1 + eps)/2 - mp.log(D + 1)/D - mu_*(1 + eps)/(4*D)
for mu_ in ('4.235', '4.110037083', '4.097'):
    m = min(budget(mp.mpf(mu_), a) for a in (0, mp.mpf(1)/2, 1))
    grid = min(budget(mp.mpf(mu_), mp.mpf(k)/2000) for k in range(1, 2000))
    print('[1,3] floor at mu = %s: min of the budget at alpha in {0,1/2,1} = %s (grid minimum %s); forced deletion per degree > %s' % (mu_, mp.nstr(m, 8), mp.nstr(grid, 8), mp.nstr(m/(1 + mp.mpf(mu_)), 7)))
print('   the exponent where the alpha = 1/2 budget vanishes (eps -> 0, D -> infinity): %s' % mp.nstr((1 + 2*mp.log(2) + mp.log(3)/2)/mp.log(2), 10))
# exact test of the structural steps on random numerators with roots in [1,3]
import random
rng = random.Random(3); tests = 0
for trial in range(60):
    n = rng.randint(1, 6); Dg = rng.randint(n, 3*n + 2)
    roots = [Fr(rng.randint(10, 30), 10) for _ in range(Dg)]
    den = lcm(*[r.denominator for r in roots])
    Np = [Fr(1)]
    for r in roots:                                   # integer polynomial prod (den*x - den*r)
        Np = [(Np[i - 1] if i > 0 else 0)*den - (Np[i] if i < len(Np) else 0)*r*den for i in range(len(Np) + 1)]
    Np = [int(c) for c in Np]
    C = lcm(*[3**(n - j)//gcd(Np[j], 3**(n - j)) for j in range(n)])
    c = [C*a for a in Np]
    assert all(c[j] % 3**(n - j) == 0 for j in range(n))
    # log coefficient and rational part of int_1^3 N(x)/x^(n+1) dx ; lcm(1..max(n, D-n)) clears the rational part
    rat = sum(Fr(cj)*(Fr(3)**(j - n) - 1)/(j - n) for j, cj in enumerate(c) if j != n)
    assert (rat*lcm(*range(1, max(n, Dg - n) + 1))).denominator == 1
    # B >= binom(D,n) 3^(n(1-alpha)):  B^D >= binom^D 3^(n(D-n))
    assert abs(c[n])**Dg >= comb(Dg, n)**Dg*3**(n*(Dg - n))
    # f(x) f(3/x) = P(4 - x - 3/x): symmetry b_{-k} = 3^k b_k of the Laurent coefficients and integrality
    a = {j - n: Fr(cj) for j, cj in enumerate(c)}
    b = {}
    for j1, v1 in a.items():
        for j2, v2 in a.items(): b[j1 - j2] = b.get(j1 - j2, 0) + v1*v2*Fr(3)**j2
    assert all(v.denominator == 1 for v in b.values()) and all(b[-k] == 3**k*b[k] for k in range(Dg + 1)) and b[Dg] != 0
    tests += 1
print('   structural steps (3-adic normalisation, lcm clearing, AM-GM bound on the log coefficient, x <-> 3/x symmetry and integrality) hold on %d random exact examples' % tests)
# ---------- (c) Mellin sum: exact 2-adic denominator of A_n = sum_r prod_i binom(r + b_i n, s_i n) 3^-r
def v2(n):
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
def mellin(a, b, n):
    s = [x_ + y_ for x_, y_ in zip(a, b)]; d = sum(s); Dn = d*n
    c = [1]*(Dn + 1)
    for r in range(Dn + 1):
        val = 1
        for bi, si in zip(b, s): val *= comb(r + bi*n, si*n)
        c[r] = val
    diff = c[:]; Bk = [diff[0]]
    for k in range(1, Dn + 1):
        diff = [diff[i + 1] - diff[i] for i in range(len(diff) - 1)]; Bk.append(diff[0])
    num = 3*sum(Bk[Dn - j] << j for j in range(Dn + 1))           # 2^(D+1) A_n
    return Dn, v2(num), Bk
import math
rows = []
for a, b in (((1, 1), (0, 0)), ((1, 1), (0, 1)), ((1, 2), (0, 0)), ((1, 1, 1), (0, 0, 1)), ((1, 2), (0, 1)), ((2, 2), (0, 1)), ((1, 1, 1), (0, 1, 2)), ((1, 3), (0, 0)), ((2, 3), (0, 1)), ((1, 1, 2), (0, 0, 0))):
    s = [x_ + y_ for x_, y_ in zip(a, b)]; d = sum(s)
    v = v2(math.factorial(d)//math.prod(math.factorial(si) for si in s))
    tmin = 0 if v == 0 else 1 + v.bit_length() + v2(d) + 2*v
    out = []
    for t in range(0, tmin + 2):
        n = 2**t
        if d*n > 1300: break
        Dn, val, Bk = mellin(a, b, n)
        out.append((t, val == v))
    rows.append((a, b, d, v, tmin, out))
ok = all(flag for a, b, d, v, tmin, out in rows for t, flag in out if t >= tmin)
for a, b, d, v, tmin, out in rows:
    print('   Mellin a=%s b=%s: d=%d v=%d threshold t>=%d ; denominator exactly 2^(dn+1-v) at t = %s ; fails at t = %s' % (a, b, d, v, tmin, [t for t, fl in out if fl], [t for t, fl in out if not fl]))
print('   theorem holds at every tested n = 2^t at or above its threshold: %s' % ok)
# half-integer pole: v_2(c_n(-1/2)) = -2dn + sum popcount(s_i n)
okh = True
for a, b in (((1, 1), (0, 1)), ((1, 2), (0, 1)), ((2, 3), (0, 2)), ((1, 1, 1), (0, 1, 1))):
    for n in (1, 2, 3, 5, 8):
        s = [x_ + y_ for x_, y_ in zip(a, b)]; d = sum(s)
        A = Fr(1)
        for bi, si in zip(b, s):
            num = Fr(1)
            for k in range(si*n): num *= (Fr(-1, 2) + bi*n - k)
            A *= num/math.factorial(si*n)
        val = v2(A.numerator) - v2(A.denominator)
        okh &= (val == -2*d*n + sum(bin(si*n).count('1') for si in s)) and (A.denominator & (A.denominator - 1) == 0)
print('   half-integer pole: v_2(c_n(-1/2)) = -2dn + sum popcount(s_i n) with a pure power-of-two denominator on 20 cases: %s' % okh)
