# Round 16 four/: the two Laurent certificates (54,56,63,72) and (56,60,63,70,72) -- my own recomputation (adapted from my Round 15 script).
from fractions import Fraction as Fr
from math import ceil, lcm
import json, sys, time, mpmath as mp, sympy as sp
mp.mp.dps = 80
t0 = time.time(); ARCH = sys.argv[1]
x = sp.symbols('x')
def run(fn, claims):
    d = json.load(open(ARCH + '/four/' + fn))
    ends = d['ends']; R = Fr(str(d['R'])); SC = d['scale']; s = len(ends)
    items = [([int(c) for c in cf], Fr(w, SC)) for cf, w in d['items']]
    polys = [sp.Poly(sum(c*x**i for i, c in enumerate(cf)), x) for cf, w in items]
    assert [p.as_expr() for p in polys[:s]] == [x - e for e in ends]
    primes = [p for p in (2, 3, 5, 7) if any(e % p == 0 for e in ends)]
    def vals(nu, de):
        out = []
        for p in primes:
            e = 0
            while nu % p == 0: nu //= p; e += 1
            while de % p == 0: de //= p; e -= 1
            out.append(e)
        assert nu == de == 1
        return out
    M = sp.Matrix([vals(b, a) for a, b in zip(ends, ends[1:])]); Tc = sum(abs(v) for v in M.inv())
    prod = sp.Poly(1, x)
    for p in polys: prod *= p
    sqf = sp.gcd(prod, prod.diff(x)).degree() == 0
    nroots = prod.count_roots(ends[0], ends[-1])
    wdeg = sum(w*p.degree() for (cf, w), p in zip(items, polys))
    print('%s: ends %s; %d factors; exponent matrix det %d, sum |inverse| = %s; product square-free %s, degree %d, real roots in [%d,%d]: %d (all real and inside: %s); weighted degree %.9f (in (1,2))' %
          (fn, ends, len(polys), M.det(), Tc, sqf, prod.degree(), ends[0], ends[-1], nroots, nroots == prod.degree(), float(wdeg)))
    for p in primes:
        r = max(sp.multiplicity(p, e) for e in ends)
        def vp(n):
            if n == 0: return 10**9
            e = 0
            while n % p == 0: n //= p; e += 1
            return e
        tot = sum(w*min(vp(c) + r*hh for hh, c in enumerate(cf)) for cf, w in items)
        print('   p = %d: r = %d, sum w_i v_i - r = %.3e (must be >= 0)' % (p, r, float(tot - r)))
    okr = okc = 0
    for n in range(1, 9):
        ts = [ceil(n*w) if i < s else 2*ceil(n*w/2) for i, (cf, w) in enumerate(items)]
        N = sp.Poly(1, x)
        for p, t in zip(polys, ts): N *= p**t
        co = [int(c) for c in N.all_coeffs()[::-1]]; D = N.degree()
        rows = []
        for j in range(s):
            A = co[n - j] if 0 <= n - j <= D else 0
            rr = []
            for a_, b_ in zip(ends, ends[1:]):
                s_ = Fr(0)
                for e, c in enumerate(co):
                    k = e + j - n
                    if k != 0 and c: s_ += Fr(c)*(Fr(b_)**k - Fr(a_)**k)/k
                rr.append(s_)
            rows.append([Fr(A)] + rr)
        det = sp.Matrix([[sp.Rational(v.numerator, v.denominator) for v in row] for row in rows]).det()
        L = lcm(*range(1, max(n, D + s - 1 - n) + 1))
        okr += det != 0; okc += all((v*L).denominator == 1 for row in rows for v in row)
        if n <= 2:
            j0 = 1; a_, b_ = ends[1], ends[2]
            mp.mp.dps = 700
            num = mp.quad(lambda t: t**(j0 - n - 1)*mp.polyval([mp.mpf(c) for c in co[::-1]], t), mp.linspace(a_, b_, 9))
            exact = mp.mpf(rows[j0][0].numerator)*mp.log(mp.mpf(b_)/a_) + mp.mpf(rows[j0][2].numerator)/rows[j0][2].denominator
            print('   n=%d: degree %d; integral (j=1, second interval) = %s; quadrature/exact - 1 = %s' % (n, D, mp.nstr(exact, 8), mp.nstr(num/exact - 1, 3)))
            mp.mp.dps = 80
    print('   exact rows n = 1..8: rank %d in %d of 8; L_n = lcm(1..max(n, D+%d-n)) clears every entry in %d of 8  [%.0f s]' % (s, okr, s - 1, okc, time.time() - t0), flush=True)
    W = [mp.mpf(w.numerator)/w.denominator for cf, w in items]
    ev = lambda cf, t: sum(c*t**i for i, c in enumerate(cf))
    g = lambda t: sum(w*mp.log(abs(ev(cf, t))) for (cf, _), w in zip(items, W)) - mp.log(t)
    dg = lambda t: sum(w*sum(i*c*t**(i - 1) for i, c in enumerate(cf) if i)/ev(cf, t) for (cf, _), w in zip(items, W)) - 1/t
    rts = sorted(mp.mpf(sp.N(r_, 60)) for p in polys for r_ in sp.real_roots(p))
    peaks = []
    for a_, b_ in zip(rts, rts[1:]):
        lo, hi = a_ + (b_ - a_)*mp.mpf(10)**-30, b_ - (b_ - a_)*mp.mpf(10)**-30
        for _ in range(220):
            mid = (lo + hi)/2
            if dg(mid) > 0: lo = mid
            else: hi = mid
        peaks.append(g((lo + hi)/2))
    U = max(peaks); Rm = mp.mpf(R.numerator)/R.denominator
    G = sum(w*mp.log(abs(ev(cf, -Rm))) for (cf, _), w in zip(items, W)) - mp.log(Rm)
    grid = max(g(ends[0] + (ends[-1] - ends[0])*mp.mpf(i)/40001) for i in range(1, 40001))
    print('   %d interior maxima (one per root gap; claimed 42); U = %s; grid maximum %s; G(R = %s) = %s' % (len(peaks), mp.nstr(U, 12), mp.nstr(grid, 10), mp.nstr(Rm, 9), mp.nstr(G, 12)))
    tstar = [1 if i < s else 2 for i in range(len(items))]
    Wc = sum(p.degree()*t for p, t in zip(polys, tstar)) + s - 1
    def maxabs(cf):
        pts = [mp.mpf(ends[0]), mp.mpf(ends[-1])]; dp = [i*c for i, c in enumerate(cf)][1:]
        if len(dp) > 1: pts += [mp.mpf(sp.N(r_, 40)) for r_ in sp.real_roots(sp.Poly(sum(c*x**i for i, c in enumerate(dp)), x)) if ends[0] <= r_ <= ends[-1]]
        return max(abs(ev(cf, t)) for t in pts)
    Ic = mp.log(max(b_ - a_ for a_, b_ in zip(ends, ends[1:]))*mp.mpf(ends[-1])**(s - 1)/ends[0]) + sum(t*mp.log(max(1, maxabs(cf))) for (cf, _), t in zip(items, tstar))
    Jc = (s - 1)*mp.log(Rm) + sum(t*mp.log(abs(ev(cf, -Rm))) for (cf, _), t in zip(items, tstar))
    assert all(abs(ev(cf, -Rm)) >= 1 for cf, _ in items)
    for delta, text in claims:
        delta = mp.mpf(delta)
        c = 1 + delta; dd = c*Wc + max(11, mp.mpf('.94')**2/(4*delta)); a = G + c; b = -U - c; mu = a/b
        K = (mp.log(2) + Jc + dd + a + mu*(Ic + dd + mp.log(2*int(Tc))))/mp.log(2)
        print('   delta = %s: -U - c = %s; mu = %s; K = %s; nu = mu + (ceil K + 2 mu)/2^24 = %s   [claimed: %s]' % (mp.nstr(delta, 8), mp.nstr(b, 8), mp.nstr(mu, 12), mp.nstr(K, 13), mp.nstr(mu + (mp.ceil(K) + 2*mu)/2**24, 12), text))
run('four_win.json', (('1.93378e-8', 'mu 2061.647732, K 33993737124'),))
run('five4_win.json', (('1.93378e-8', 'mu 106.081624, K 1764774142'), (mp.mpf(1)/5000, 'mu 106.447861, K 216035'), (mp.mpf(1)/40000, 'mu 106.127237, K 1410307, nu 106.211310')))
