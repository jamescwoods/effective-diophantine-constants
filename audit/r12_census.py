# Round 12, reflected pure (2,5) triples: census and the analytic floors.  My own code.
from fractions import Fraction as Fr
from math import gcd, lcm, sqrt, log
import numpy as np, mpmath as mp, time, json, sys
t0 = time.time()
def strip25(n):
    e2 = e5 = 0
    while n % 2 == 0: n //= 2; e2 += 1
    while n % 5 == 0: n //= 5; e5 += 1
    return n, e2, e5
triples = []
for S in range(5, 3001):
    groups = {}
    for x in range((S + 1)//2, S):
        num, a2, a5 = strip25(x); den, b2, b5 = strip25(S - x)
        g = gcd(num, den)
        groups.setdefault((num//g, den//g), []).append((x, a2 - b2, a5 - b5))
    for key, lst in groups.items():
        if len(lst) < 3: continue
        m = len(lst)
        for i in range(m):
            for j in range(i + 1, m):
                for k in range(j + 1, m):
                    x0, x1, x2 = lst[i][0], lst[j][0], lst[k][0]
                    if gcd(gcd(S, x0), gcd(x1, x2)) != 1: continue
                    d1 = (lst[j][1] - lst[i][1], lst[j][2] - lst[i][2]); d2 = (lst[k][1] - lst[j][1], lst[k][2] - lst[j][2])
                    if d1[0]*d2[1] - d1[1]*d2[0] != 0: triples.append((S, x0, x1, x2))
print('primitive pure (2,5) reflected triples with 5 <= S <= 3000: %d (claimed 4,360)  [%.0f s]' % (len(triples), time.time() - t0))
eta = 0.99995
us = np.concatenate((np.linspace(1.0, 3.0, 4001), np.linspace(3.0, 20.0, 3401)))
F = np.where(us > 1, us*np.log(us) - (us - 1)*np.log(np.maximum(us - 1, 1e-300)), 0.0)
ell = eta*np.maximum(1, 2*us - 2)
decay = []; minE_all = 1e9; pole15 = []; bad1 = badc = badB = 0
for S, x0, x1, x2 in triples:
    Lq = x2*(S - x2); Uq = x0*(S - x0)
    T = S*lcm(S, x0, x1, x2, S - x0, S - x1, S - x2)
    c = (Uq - Lq)/4; rho = (sqrt(Uq) + sqrt(Lq))**2/(Uq - Lq); Bq = (sqrt(Uq) + sqrt(Lq))**2/4
    mean = np.maximum(0, log(T) - us*log(Uq)) + us*log(c) - log(Bq)
    pole = log(T*(Uq - Lq)/(4*Lq*Uq)) - (us - 1)*log(rho)
    E = ell + np.maximum(mean, pole)
    if E.min() <= 0:
        J = ell + np.maximum(log(T/Uq), (us - 1)*log(Lq)) + F
        neg = E < 0
        decay.append(((S, x0, x1, x2), float(np.min(J[neg]/(-E[neg]))), float(us[neg].min()), float(us[neg].max()), float(E.min()), (us, J, E)))
    else: minE_all = min(minE_all, E.min())
    e1 = eta + log(T*(Uq - Lq)/(4*Lq*Uq)); bad1 += (e1 <= 0); badc += (c < 1); badB += (eta*38 <= log(Bq))
    # the 'three-half-degree pole test': at u <= 3/2 does the cleared error decay?
    i15 = us <= 1.5
    if (ell[i15] + np.maximum(mean, pole)[i15]).min() <= 0: pole15.append((S, x0, x1, x2))
print('triples whose cleared uniform error can decay for some degree ratio in [1,20]: %d (claimed 3); u <= 1 covered (pole bound at u=1 positive) fails for %d triples; c >= 1 fails for %d; .99995*38 > log B fails for %d' % (len(decay), bad1, badc, badB))
for tr, mu, ulo, uhi, emin, _ in decay:
    print('   %s: analytic exponent floor inf J/(-E) = %.4f, decay window u in [%.3f, %.3f], most negative E %.5f' % (tr, mu, ulo, uhi, emin))
print('   claimed floors: S=234: 17.021 ; S=342: 35.810 ; S=18: 12.119 from these two inequalities alone, 52.40 with the endpoint dual')
print('   triples that can decay with u <= 3/2: %s (claimed only S = 234)' % pole15)
# S = 18: replay of the archived dual (trace_dual.json)
d = json.load(open(sys.argv[1] + '/five/trace_dual.json'))
sc = d['scale']; kap = d['kappa']/sc; nu = [x/sc for x in d['nu']]; Nn = d['N']
lam = [((72 + 9*i/Nn, 72 + 9*j/Nn), w/sc) for (i, j), w in d['intervals']]
assert abs(sum(w for _, w in lam) - 1) < 1e-7 and sum(nu) <= 1 + 1e-12 and 0 <= kap <= 1 and all(w > 0 for _, w in lam)
tr = [6480, 72, 80, 81]; rr = [0, 72, 80, 81]
C = eta*(1 - 3*kap) + sum(n_*log(t) for n_, t in zip(nu, tr)) - sum(w*log((sqrt(h) + sqrt(l))**2/4) for (l, h), w in lam)
def Bv(v, atom=None):
    val = 2*eta*kap
    for (l, h), w in lam:
        cI = (h - l)/4; val += w*(log(cI) + np.arccosh(max(1.0, abs(v - (l + h)/2)/(2*cI))))
    for n_, r in zip(nu, rr):
        if r == 0: val -= n_*log(v)
        elif atom == r: val -= n_*log(r)
        else: val -= n_*log(abs(v - r))
    return val
grid = [72 + 9*k/200000 for k in range(1, 200000)]
grid = [v for v in grid if min(abs(v - 80), abs(v - 72), abs(v - 81)) > 1e-9]
infB = min(min(Bv(v) for v in grid), Bv(72, 72), Bv(80, 80), Bv(81, 81))
low = C + 3*min(0, infB)
print('   S=18 dual: kappa %.3f, nu %s (r = 0,72,80,81), %d intervals; C = %.6f, inf B = %.6f (atoms: %.4f %.4f %.4f); C + 3 min(0, inf B) = %.6f (claimed > -0.13159)' % (kap, nu, len(lam), C, infB, Bv(72, 72), Bv(80, 80), Bv(81, 81), low))
us, J, E = decay[0][5]
m = us <= 3.0
Eact = np.maximum(E[m], low)
neg = Eact < 0
print('   S=18 floor with the dual: inf over u in [1,3] of J/(-max(E, %.5f)) = %.3f (claimed 52.40); outside [1,3] E >= %.4f' % (low, float(np.min(J[m][neg]/(-Eact[neg]))), float(E[~m].min())))
