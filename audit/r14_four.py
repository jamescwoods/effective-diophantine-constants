# Round 14 Track B: the 22-factor four-number profile (raw weights).  My own recomputation of the rates, exponents and losses,
# plus exact rows at n = 1..8 (rank 4, clearing) and a quadrature check.
import json, sys, mpmath as mp, time
from fractions import Fraction as Fr
from math import lcm, ceil
mp.mp.dps = 50
t0 = time.time()
prof = json.load(open(sys.argv[1] + '/effective_raw_profile.json'))
FAC = prof['factors']; A_ = prof['w']; B = prof['B']; R = mp.mpf(str(prof['R']))
W = [Fr(a, B) for a in A_]
deg = [len(c) - 1 for c in FAC]; D0 = sum(deg); T = 2*D0 + 3
D = sum(w*d for w, d in zip(W, deg)); assert 1 < D < 2
ev = lambda c, x: sum(ci*x**i for i, ci in enumerate(c))
roots = []
for c in FAC:
    rs = mp.polyroots([mp.mpf(v) for v in c[::-1]], maxsteps=500, extraprec=400) if len(c) > 2 else [mp.mpf(-c[0])/c[1]]
    assert all(abs(mp.im(r)) < mp.mpf(10)**-25 and 36 - mp.mpf(10)**-20 <= mp.re(r) <= 48 + mp.mpf(10)**-20 for r in rs), c
    roots += [mp.re(r) for r in rs]
roots.sort(); assert len(roots) == D0 and all(b - a > mp.mpf(10)**-12 for a, b in zip(roots, roots[1:]))
Wm = [mp.mpf(w.numerator)/w.denominator for w in W]
lg = lambda x: sum(w*mp.log(abs(ev(c, x))) for w, c in zip(Wm, FAC)) - mp.log(abs(x))
dl = lambda x: sum(w*sum(i*ci*x**(i - 1) for i, ci in enumerate(c) if i)/ev(c, x) for w, c in zip(Wm, FAC)) - 1/x
peaks = []
for a, b in zip(roots, roots[1:]):
    lo, hi = a + (b - a)*mp.mpf(10)**-14, b - (b - a)*mp.mpf(10)**-14
    assert dl(lo) > 0 > dl(hi)
    for _ in range(170):
        mid = (lo + hi)/2
        if dl(mid) > 0: lo = mid
        else: hi = mid
    peaks.append(lg((lo + hi)/2))
U = max(peaks); G = lg(-R)
def vp(n, p):
    n = abs(n); v = 0
    while n % p == 0: n //= p; v += 1
    return v
E = mp.mpf(0); deficits = {}
for p, r in ((2, 4), (3, 2), (5, 1)):
    tot = sum(w*min(vp(c, p) + r*i for i, c in enumerate(z) if c) for w, z in zip(W, FAC))
    deficits[p] = float(r - tot); E += max(0, mp.mpf(r) - mp.mpf(tot.numerator)/tot.denominator)*mp.log(p)
print('22 factors: degree %d, weighted degree %.9f, %d interior maxima; U = %s (claimed max -1.3581874099); G = %s at R = %s; endpoint deficits %s -> E = %s'
      % (D0, float(D), len(peaks), mp.nstr(U, 12), mp.nstr(G, 12), prof['R'], {k: round(v, 12) for k, v in deficits.items()}, mp.nstr(E, 6)))
tI = [1 if i < 4 else 2 for i in range(len(FAC))]
def maxabs(c):
    cand = [mp.mpf(36), mp.mpf(48)]
    if len(c) > 2:
        dc = [i*ci for i, ci in enumerate(c)][1:]
        rs = mp.polyroots([mp.mpf(v) for v in dc[::-1]], maxsteps=500, extraprec=400) if len(dc) > 2 else [mp.mpf(-dc[0])/dc[1]]
        cand += [mp.re(r) for r in rs if abs(mp.im(r)) < mp.mpf(10)**-20 and 36 <= mp.re(r) <= 48]
    return max(abs(ev(c, x)) for x in cand)
I0 = mp.log(mp.mpf(4*5*48**3)/36) + sum(t*mp.log(max(1, maxabs(c))) for t, c in zip(tI, FAC))
J0 = mp.log(2) + 3*mp.log(R) + sum(t*mp.log(abs(ev(c, -R))) for t, c in zip(tI, FAC))
assert all(abs(ev(c, -R)) >= 1 for c in FAC)
eps0 = mp.mpf('1.93378e-8'); ln2 = mp.log(2)
def row(delta, dconst, n0=0, norm=34):
    c = E + 1 + delta; d = T*(1 + delta) + dconst
    h = -U - c; j0 = G + c; mu = j0/h
    K = mp.ceil((J0 + d + j0*(n0 + 1) + mu*(I0 + mp.log(norm) + d))/ln2)
    return mu, int(K)
for label, delta, dconst, claim_mu, claim_K in (
        ('raw all-height (Cor. 15.1, eps0)', eps0, mp.mpf('0.94')**2/(4*eps0), '14.513535245481', 255674909),
        ('moderate (psi <= (1+1/8000)x + 824)', mp.mpf(1)/8000, mp.mpf(824), '14.518950200', 26778),
        ('standalone (delta 1e-5)', mp.mpf(10)**-5, max(mp.mpf(11), mp.mpf('0.94')**2/(4*mp.mpf(10)**-5)), '14.513967533', 502743)):
    mu, K = row(delta, dconst)
    print('   %s: mu = %s (claimed %s), K = %d (claimed %d) %s' % (label, mp.nstr(mu, 14), claim_mu, K, claim_K, 'ok' if mu <= mp.mpf(claim_mu) and K <= claim_K else 'MISMATCH'))
mu_far, _ = row(mp.mpf(2)**-41, mp.mpf(0))
print('   far tail (my PNT-proof epsilon 2^-41): mu = %s (claimed 14.513534407957)' % mp.nstr(mu_far, 14))
for cap, den, A, claim_slope, claim_end, norm in ((23, 7000, -326, '14.519724193', '14.519845190', 16), (24, 9500, -314, '14.518094823', '14.518168733', 2)):
    mu, K = row(mp.mpf(1)/den, mp.mpf(A), norm=norm)
    print('   optimal-prefactor tail 2^%d, delta 1/%d, intercept %d: slope %s (claimed %s), K = %d, slope + max(0,K)/2^%d = %s (claimed %s)' % (cap, den, A, mp.nstr(mu, 11), claim_slope, K, cap, mp.nstr(mu + mp.mpf(max(0, K))/2**cap, 11), claim_end))
# exact rows at n = 1..8 with the rounded schedule
def pmul(f, g):
    r = [0]*(len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for k, b in enumerate(g): r[i + k] += a*b
    return r
Epts = (36, 40, 45, 48); entries = 0
def det(M):
    M = [r[:] for r in M]; d = Fr(1); nn = len(M)
    for i in range(nn):
        piv = next((k for k in range(i, nn) if M[k][i] != 0), None)
        if piv is None: return Fr(0)
        if piv != i: M[i], M[piv] = M[piv], M[i]; d = -d
        d *= M[i][i]
        for k in range(i + 1, nn):
            f = M[k][i]/M[i][i]
            for c in range(i, nn): M[k][c] -= f*M[i][c]
    return d
for n in range(1, 9):
    s = [ceil(n*w) if i < 4 else 2*ceil(n*w/2) for i, w in enumerate(W)]
    N0 = [1]
    for c, e in zip(FAC, s):
        for _ in range(e): N0 = pmul(N0, c)
    h = n; Dn = len(N0) - 1
    rows = []
    for j in range(4):
        A = N0[h - j] if 0 <= h - j <= Dn else 0
        rows.append([Fr(A)] + [sum(Fr(c)*(Fr(e2)**(t + j - h) - Fr(e1)**(t + j - h))/(t + j - h) for t, c in enumerate(N0) if t + j - h != 0) for e1, e2 in zip(Epts, Epts[1:])])
    assert det(rows) != 0
    cut = max(h, Dn + 3 - h); L = lcm(*range(1, cut + 1))
    Ecl = 1
    for p, r in ((2, 4), (3, 2), (5, 1)):
        Vp = min(vp(c, p) + r*i for i, c in enumerate(N0) if c); Ecl *= p**max(0, r*h - Vp)
    assert all((Ecl*L*v).denominator == 1 for row in rows for v in row)
    entries += 16
    if n == 1:
        cut1 = cut
        mp.mp.dps = 400
        f = lambda x: mp.fprod(ev(c, x)**e for c, e in zip(FAC, s))/x**(n + 1)
        for k, (e1, e2) in enumerate(zip(Epts, Epts[1:])):
            q = mp.quad(f, mp.linspace(e1, e2, 13)); exv = mp.mpf(rows[0][0].numerator)*mp.log(mp.mpf(e2)/e1) + mp.mpf(rows[0][k + 1].numerator)/rows[0][k + 1].denominator
            assert abs(q - exv) < mp.mpf(10)**-60*abs(q), (k, mp.nstr(abs(q/exv - 1), 5))
        mp.mp.dps = 50
print('exact rows: %d rational entries at n = 1..8, rank 4 at every n, cleared by E*lcm(1..cutoff) (cutoff at n=1: %d, claimed 104); j=0 row at n=1 agrees with quadrature to 60+ digits  [%.0f s]' % (entries, cut1, time.time() - t0))
