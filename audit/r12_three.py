# Round 12, forms in 1, ln 2, ln 3 (S = 70 full-lcm profiles): my own recomputation of the base rates and exponents.
import ast, re, sys, mpmath as mp
from fractions import Fraction as Fr
from math import comb
mp.mp.dps = 40
def load(fn):
    src = open(fn).read()
    fac = ast.literal_eval(re.search(r'FACTORS=(\[.*?\])\n', src, re.S).group(1))
    R = int(re.search(r'R_MILLIONTHS=(\d+)', src).group(1))
    return fac, Fr(R, 10**6)
def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def run(name, fn, claims):
    fac, R = load(fn)
    v = [Fr(s, 10**11) for _, s in fac]; P = [c for c, _ in fac]
    assert sum((len(c) - 1)*w for c, w in zip(P, v)) == Fr(3, 2)
    ev = lambda c, t: sum(ci*t**(len(c) - 1 - i) for i, ci in enumerate(c))
    # roots of all factors lie in [0,49]
    roots = []
    for c in P:
        rs = mp.polyroots([mp.mpf(x) for x in c], maxsteps=500, extraprec=300) if len(c) > 2 else [mp.mpf(-c[1])/c[0]]
        assert all(abs(mp.im(r)) < mp.mpf(10)**-25 and -mp.mpf(10)**-25 <= mp.re(r) <= 49 + mp.mpf(10)**-25 for r in rs), (c, rs)
        roots += [mp.re(r) for r in rs]
    roots = sorted(set([mp.mpf(0)] + [r for r in roots if r > mp.mpf(10)**-20] + [mp.mpf(49)]))
    vm = [mp.mpf(w.numerator)/w.denominator for w in v]
    lg = lambda t: sum(w*mp.log(abs(ev(c, t)), 2) for w, c in zip(vm, P)) - mp.log(1225 - t, 2)
    dl = lambda t: sum(w*sum((len(c) - 1 - i)*ci*t**(len(c) - 2 - i) for i, ci in enumerate(c[:-1]))/ev(c, t) for w, c in zip(vm, P)) + 1/(1225 - t)
    peaks = []
    for a, b in zip(roots, roots[1:]):
        if b - a < mp.mpf(10)**-15: continue
        lo, hi = a + (b - a)*mp.mpf(10)**-12, b - (b - a)*mp.mpf(10)**-12
        if not (dl(lo) > 0 > dl(hi)): continue
        for _ in range(140):
            mid = (lo + hi)/2
            if dl(mid) > 0: lo = mid
            else: hi = mid
        peaks.append(lg((lo + hi)/2))
    mx = max(peaks)
    Rm = mp.mpf(R.numerator)/R.denominator; T = (35 + Rm)**2
    a1 = sum(w*mp.log(abs(ev(c, T)), 2) for w, c in zip(vm, P)) - mp.log(Rm*(70 + Rm), 2)
    # clearing: p = 2,3,5,7 with r_p = (3,1,1,1), T_p = v_p(70) = (1,0,1,1); v_ip = min_j (v_p([x^j] P_i((x-35)^2)) + j r_p)
    clear = mp.mpf(0); det = {}
    for p, r, Tp in ((2, 3, 1), (3, 1, 0), (5, 1, 1), (7, 1, 1)):
        tot = Fr(0)
        for c, w in zip(P, v):
            # expand P((x-35)^2) in powers of x
            poly = [0]
            for ci in c:
                poly = [0, 0] + poly if False else poly
                # Horner in t = x^2 - 70x + 1225
                new = [0]*(len(poly) + 2)
                for i, a in enumerate(poly):
                    new[i] += 1225*a; new[i + 1] -= 70*a; new[i + 2] += a
                new[0] += ci; poly = new
            tot += w*min(vp(a, p) + j*r for j, a in enumerate(poly) if a)
        det[p] = float(r + Tp - tot)
        clear += max(0, mp.mpf(r + Tp) - mp.mpf(tot.numerator)/tot.denominator)*mp.log(p, 2)
    print('%s: %d factors, degree %d in t, R = %s; %d interior maxima, max log2 profile %s; coefficient rate log2 %s; clearing rate log2 %s (per-prime deficits %s)'
          % (name, len(P), sum(len(c) - 1 for c in P), R, len(peaks), mp.nstr(mx, 11), mp.nstr(a1, 11), mp.nstr(clear, 10), {k: round(x, 5) for k, x in det.items()}))
    for d, mu0 in claims:
        l = (1 + mp.mpf(1)/d)/mp.log(2)
        mu = (a1 + clear + l)/(-mx - clear - l)
        print('   delta 1/%d: exponent %s (claimed %s) %s' % (d, mp.nstr(mu, 11), mu0, 'ok' if mu <= mp.mpf(mu0) + mp.mpf(10)**-9 else 'MISMATCH'))
    return mx, a1, clear
z = sys.argv[1]
run('compact profile', z + '/three/profile_compact.py', [(8000, '4.110542197'), (20000, '4.110273397'), (100000, '4.110130048'), (1000000, '4.110097796'), (3000000, '4.110095406'), (10000000, '4.110094570')])
run('sharp profile', z + '/three/profile_sharp.py', [(8000, '4.110484689'), (20000, '4.110215901'), (100000, '4.110072559'), (1000000, '4.110040308'), (3000000, '4.110037919'), (10000000, '4.110037083')])
