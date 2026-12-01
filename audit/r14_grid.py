# Round 14 Track A: my own evaluation of the ideal endpoint-only score over the whole box B <= 60 (floating point).
import numpy as np, time
from math import gcd, log, floor
from fractions import Fraction as Fr
from scipy.special import digamma
t0 = time.time()
prof = [(a, b, c, B) for B in range(2, 61) for a in range(1, B) for b in range(1, B) for c in range(1, B) if B < a + b + c < 2*B and gcd(gcd(a, b), gcd(c, B)) == 1]
P = np.array(prof, dtype=np.float64); a, b, c, B = P.T
print('profiles in the box: %d (claimed 1,936,769)' % len(prof))
w = np.stack((a/B, b/B, c/B)); T = w.sum(0); D = np.maximum(1, 2*(T - 1))
z = np.array([0.0, 25.0, 49.0]); v = 1225 - z
def fU(t): return sum(w[i]*np.log(np.abs(t - z[i])) for i in range(3)) - np.log(1225 - t)
def dU(t): return sum(w[i]/(t - z[i]) for i in range(3)) + 1/(1225 - t)
def peak(lo, hi):
    lo = np.full(len(prof), lo + 1e-12); hi = np.full(len(prof), hi - 1e-12)
    for _ in range(70):
        mid = (lo + hi)/2; g = dU(mid) > 0
        lo = np.where(g, mid, lo); hi = np.where(g, hi, mid)
    return fU((lo + hi)/2)
U = np.maximum(peak(0, 25), peak(25, 49))
lo = np.full(len(prof), 1e-9); hi = np.full(len(prof), 1e9)
for _ in range(90):
    mid = np.sqrt(lo*hi); g = sum(w[i]*mid/(mid + v[i]) for i in range(3)) - 1 > 0
    hi = np.where(g, mid, hi); lo = np.where(g, lo, mid)
y = np.sqrt(lo*hi); V = sum(w[i]*np.log(y + v[i]) for i in range(3)) - np.log(y)
Rr = np.sqrt(1225 + y) - 35
Cend = (np.maximum(0, 4 - (4*b + 3*c)/B)*log(2) + np.maximum(0, 1 - (b + c)/B)*log(3) + np.maximum(0, 2 - 2*(a + b)/B)*log(5) + np.maximum(0, 2 - 2*(a + c)/B)*log(7))
# best conceivable score: full credit G = D  (C = Cend)
with np.errstate(divide='ignore', invalid='ignore'):
    best = np.where(-U - Cend > 0, (V + Cend)/(-U - Cend), np.inf)
cand = np.nonzero(best < 4.0535)[0]
print('profiles that could score below 4.0535 even with the whole prime credit: %d  [%.0f s]' % (len(cand), time.time() - t0))
def mass(a_, b_, c_, B_):
    T_ = Fr(a_ + b_ + c_, B_); D_ = max(Fr(1), 2*(T_ - 1)); sl = T_ - 1
    cuts = {Fr(i) for i in range(B_ + 1)} | {Fr(B_*(2*k + 1), 2*a_) for k in range(a_)} | {Fr(B_*k, b_) for k in range(b_ + 1)} | {Fr(B_*k, c_) for k in range(c_ + 1)}
    cuts = sorted(x for x in cuts if 0 <= x <= B_)
    fr = lambda x: x - floor(x)
    ls = []; zs = []
    for l, r in zip(cuts, cuts[1:]):
        mid = (l + r)/2
        E = fr(Fr(a_, B_)*mid - Fr(1, 2)) + fr(Fr(b_, B_)*mid) + fr(Fr(c_, B_)*mid) - fr(mid)
        El = E - sl*(mid - l)
        if El < 0:
            ls.append(l); zs.append(min(r, l - El/sl))
    ls = np.array([float(x) for x in ls]); zs = np.array([float(x) for x in zs])
    d0 = float(1/D_)
    l0 = np.maximum(ls, d0); k0 = np.where(zs > l0, 1/l0 - 1/zs, 0.0).sum()
    rest = ((digamma(1 + zs/B_) - digamma(1 + ls/B_))/B_).sum()
    return k0 + rest
scores = []
for i in cand:
    a_, b_, c_, B_ = prof[i]
    G = mass(a_, b_, c_, B_); C = Cend[i] + D[i] - G
    if -U[i] - C > 0: scores.append(((V[i] + C)/(-U[i] - C), prof[i], Rr[i]))
scores.sort()
print('evaluated %d candidates exactly; the ten smallest ideal scores:  [%.0f s]' % (len(cand), time.time() - t0))
for s, p, r in scores[:10]: print('   %.9f  %s  (Cauchy radius %.3f)' % (s, p, r))
print('profiles with ideal score below 4.052932: %s' % [p for s, p, r in scores if s < 4.052932])
print('claimed: unique minimiser (13,14,14;27) in [4.052931482, 4.052931483]; (11,12,12;23) 4.052938482; (12,13,13;25) 4.053255398; (23,25,25;48) 4.053205564')
