# Round 14 Track B, remaining items: (1) the B = 2981 compact profile and its isolated deletion gain; (2) the dilation
# resonance law; (3) adversarial sampling of the pure-triple continuum obstruction.  My own code.
import json, sys, numpy as np, mpmath as mp, random, time
from fractions import Fraction as Fr
from math import log, lcm, floor
mp.mp.dps = 40
t0 = time.time()
d = json.load(open(sys.argv[1] + '/bsearch_align_2981.json'))
FAC = d['factors']; B = d['B']; R = mp.mpf(str(d['R'])); W = [Fr(a, B) for a in d['w']]
ev = lambda c, x: sum(ci*x**i for i, ci in enumerate(c))
dsum = sum(w*(len(c) - 1) for w, c in zip(W, FAC)); assert dsum == Fr(5340, 2981) and all(a % 2 == 0 for a in d['w'])
roots = []
for c in FAC:
    rs = mp.polyroots([mp.mpf(v) for v in c[::-1]], maxsteps=300, extraprec=300) if len(c) > 2 else [mp.mpf(-c[0])/c[1]]
    roots += [mp.re(r) for r in rs]
roots.sort()
Wm = [mp.mpf(w.numerator)/w.denominator for w in W]
lg = lambda x: sum(w*mp.log(abs(ev(c, x))) for w, c in zip(Wm, FAC)) - mp.log(abs(x))
dl = lambda x: sum(w*sum(i*ci*x**(i - 1) for i, ci in enumerate(c) if i)/ev(c, x) for w, c in zip(Wm, FAC)) - 1/x
peaks = []
for a, b in zip(roots, roots[1:]):
    lo, hi = a + (b - a)*mp.mpf(10)**-14, b - (b - a)*mp.mpf(10)**-14
    for _ in range(150):
        mid = (lo + hi)/2
        if dl(mid) > 0: lo = mid
        else: hi = mid
    peaks.append(lg((lo + hi)/2))
U = max(peaks); G = lg(-R)
ep = mp.mpf('2.361e-8'); eta = mp.mpf('2.4e-8'); lo_, hi_ = mp.mpf(B)/2, mp.mpf(B + 1)/2
raw = 1/lo_ - 1/hi_; mass = (1 - eta)/lo_ - (1 + eta)/hi_
mu = lambda cr: (G + 1 + ep - cr)/(-U - (1 + ep - cr))
print('B=2981 profile: weighted degree %s, %d maxima, U = %s (claimed max -1.3572804498), G = %s (claimed 4.1958349300); chamber mass 1/%s (claimed 1/4444671), rigorous gain %s (claimed > 2.249563326e-7)'
      % (dsum, len(peaks), mp.nstr(U, 11), mp.nstr(G, 11), mp.nstr(1/raw, 9), mp.nstr(mass, 10)))
print('   exponent without deletion %s (claimed 14.54273610234), with deletion %s (claimed 14.54272631609), saving %s (claimed > 9.78624e-6)' % (mp.nstr(mu(0), 13), mp.nstr(mu(mass), 13), mp.nstr(mu(0) - mu(mass), 6)))
n, p = 1500, 2999; N = B*n
print('   literal example n=1500, p=2999: residual degree %d (claimed 2670), pole residue %d (claimed 2990); deletes for j<=3: %s' % (sum((len(c) - 1)*((a*n) % p) for c, a in zip(FAC, d['w'])), N % p, sum((len(c) - 1)*((a*n) % p) for c, a in zip(FAC, d['w'])) + 3 < N % p))
# (2) resonance: L(eps) for v = (1/2,1/2), degrees (1,2): predicted (|E|/B) eps ln(1/eps) with E = {0}, B = 2  -> slope 1/2
def gapmass(vs, ds, eps, Smax):
    us = [float(v)*(1 + eps) for v in vs]
    bp = [np.arange(1, Smax + 1, dtype=float)] + [np.arange(1, int(u*Smax) + 2)/u for u in us]
    bp = np.unique(np.concatenate(bp + [np.array([1.0, float(Smax)])])); bp = bp[(bp >= 1) & (bp <= Smax)]
    l, r = bp[:-1], bp[1:]; mid = (l + r)/2
    fr = lambda x: x - np.floor(x)
    Emid = sum(dd*fr(u*mid) for dd, u in zip(ds, us)) - fr(mid); sl = sum(dd*u for dd, u in zip(ds, us)) - 1
    # region where E < 0 inside the piece (E affine with slope sl > 0)
    El = Emid - sl*(mid - l); z = np.minimum(r, l + np.maximum(0, -El)/sl)
    return float(np.sum(np.where(z > l, 1/l - 1/z, 0)))
for vs, ds, pred in (((Fr(1, 2), Fr(1, 2)), (1, 2), 0.5), ((Fr(1, 3), Fr(1, 3), Fr(1, 3)), (2, 1, 2), 1/3), ((Fr(2, 5), Fr(3, 5)), (2, 1), None)):
    Bq = lcm(*[v.denominator for v in vs]); Eset = [h for h in range(Bq) if sum(dd*(h*v - floor(h*v)) for dd, v in zip(ds, vs)) < 1]
    e1, e2 = 1e-4, 1e-6
    L1, L2 = gapmass(vs, ds, e1, 4_000_000), gapmass(vs, ds, e2, 4_000_000)
    print('   resonance v=%s d=%s: |E|/B = %d/%d ; mass at eps=0: %.2e ; measured slope [L(e2)/e2 - L(e1)/e1]/ln(e1/e2) = %.4f' % ([str(v) for v in vs], ds, len(Eset), Bq, gapmass(vs, ds, 0.0, 200000), (L2/e2 - L1/e1)/log(e1/e2)))
# (3) pure triples: adversarial sampling of the lower-bound functional over the weight polytope
def functional(tri, Wv, Smax=400):
    a1, a2, a3 = tri; L = lcm(*tri)
    xs = np.concatenate([np.linspace(a1, a2, 2002)[1:-1], np.linspace(a2, a3, 2002)[1:-1]])
    g = sum(w*np.log(np.abs(xs - a)) for w, a in zip(Wv, tri)) - np.log(xs)
    phys = g.max()
    def vp(n, p):
        v = 0
        while n % p == 0: n //= p; v += 1
        return v
    end = sum(log(p)*max(0.0, vp(L, p) - sum(w*vp(a, p) for w, a in zip(Wv, tri))) for p in (2, 5))
    # deletion mass: s >= 1, sum {W_i s} < {s}
    bp = [np.arange(1, Smax + 1, dtype=float)] + [np.arange(1, int(w*Smax) + 2)/w for w in Wv if w > 1e-9]
    bp = np.unique(np.concatenate(bp)); bp = bp[(bp >= 1) & (bp <= Smax)]
    l, r = bp[:-1], bp[1:]; mid = (l + r)/2
    fr = lambda x: x - np.floor(x)
    Emid = sum(fr(w*mid) for w in Wv) - fr(mid); sl = sum(Wv) - 1
    El = Emid - sl*(mid - l)
    if abs(sl) < 1e-12: z = np.where(Emid < 0, r, l)
    elif sl > 0: z = np.minimum(r, l + np.maximum(0, -El)/sl)
    else:
        # decreasing: negative on (l + El/(-sl), r)
        zl = np.maximum(l, l + np.maximum(0, El)/(-sl)); z = None
    if z is not None: m = float(np.sum(np.where(z > l, 1/l - 1/z, 0)))
    else: m = float(np.sum(np.where(r > zl, 1/zl - 1/r, 0)))
    return phys + end + 1 - m - 1/Smax          # lcm rate 1; tail of the deletion mass bounded by 1/Smax
rng = random.Random(8)
for tri, claim in (((2, 4, 5), 0.13441548), ((4, 5, 10), 0.12385713), ((4, 5, 8), 0.12002670), ((5, 8, 10), 0.12001198)):
    best = (9, None)
    for it in range(6000):
        Wv = [rng.random()*2 for _ in range(3)]; s_ = sum(Wv)
        if not (1 - 1/1024 <= s_ <= 2): continue
        val = functional(tri, Wv, 150)
        if val < best[0]: best = (val, Wv)
    # local refinement around the best point
    cur = best
    for step in (0.05, 0.02, 0.008, 0.003, 0.001):
        for it in range(250):
            Wv = [max(0.0, w + rng.uniform(-step, step)) for w in cur[1]]
            if not (1 - 1/1024 <= sum(Wv) <= 2): continue
            val = functional(tri, Wv, 150)
            if val < cur[0]: cur = (val, Wv)
    fine = functional(tri, cur[1], 3000)
    print('   triple %s: smallest value of the lower-bound functional found by random + local search: %.5f at W = %s (their accepted box minimum %.5f; any value below 0.12 would be a counterexample)' % (tri, fine, [round(w, 4) for w in cur[1]], claim))
print('[%.0f s]' % (time.time() - t0))
