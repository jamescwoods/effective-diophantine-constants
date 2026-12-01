# Round 14 Track A: perturbed reflected profile w = (13,14,14)/27 + 1/Q.  My own recomputation of U, V, the ideal prime mass
# (direct integration over s = N/p up to 12Q) and the exponent 4.052931321135.
import numpy as np, mpmath as mp, time, sys
mp.mp.dps = 40
t0 = time.time()
Q = 20_000_000
w = [mp.mpf(13)/27 + mp.mpf(1)/Q, mp.mpf(14)/27 + mp.mpf(1)/Q, mp.mpf(14)/27 + mp.mpf(1)/Q]
dn = [0, 25, 49]
lg = lambda t: sum(wi*mp.log(abs(t - d), 2) for wi, d in zip(w, dn)) - mp.log(1225 - t, 2)
dl = lambda t: sum(wi/(t - d) for wi, d in zip(w, dn)) + 1/(1225 - t)
peaks = []
for a_, b_ in ((0, 25), (25, 49)):
    lo, hi = mp.mpf(a_) + mp.mpf(10)**-20, mp.mpf(b_) - mp.mpf(10)**-20
    for _ in range(140):
        mid = (lo + hi)/2
        if dl(mid) > 0: lo = mid
        else: hi = mid
    peaks.append(lg((lo + hi)/2))
U = max(peaks)
R = mp.mpf('24.485727'); Tt = (35 + R)**2
V = sum(wi*mp.log(abs(Tt - d), 2) for wi, d in zip(w, dn)) - mp.log(R*(70 + R), 2)
print('U = %s (claimed upper -3.880799858462) ; V = %s (claimed upper 6.710101784877)' % (mp.nstr(U, 14), mp.nstr(V, 14)))
# ideal mass: integral over 1 <= s <= 12 Q of 1[E(s) < 0] ds / s^2, E(s) = {w0 s - 1/2} + {w1 s} + {w2 s} - {s}
LD = np.longdouble
w0, w1, w2 = [LD(13)/27 + LD(1)/Q, LD(14)/27 + LD(1)/Q, LD(14)/27 + LD(1)/Q]
slope = w0 + w1 + w2 - 1
Smax = 12*Q
def chunk(sa, sb):
    # breakpoints in (sa, sb): integers, (k+1/2)/w0, k/w1, k/w2
    ks = np.arange(int(np.ceil(sa)), int(np.floor(sb)) + 1, dtype=np.int64)
    k0 = np.arange(int(np.floor(float(w0*sa - LD(.5)))) - 1, int(np.ceil(float(w0*sb - LD(.5)))) + 2, dtype=np.int64)
    k1 = np.arange(int(np.floor(float(w1*sa))) - 1, int(np.ceil(float(w1*sb))) + 2, dtype=np.int64)
    bp = np.concatenate((ks.astype(LD), (k0.astype(LD) + LD(.5))/w0, k1.astype(LD)/w1, [LD(sa), LD(sb)]))
    bp = np.unique(bp[(bp >= sa) & (bp <= sb)])
    l = bp[:-1]; r = bp[1:]
    mid = (l + r)/2
    def fr(x): return x - np.floor(x)
    Emid = fr(w0*mid - LD(.5)) + 2*fr(w1*mid) - fr(mid)          # w1 = w2
    El = Emid - slope*(mid - l)                                   # right-limit at l (E affine on the piece)
    z = l + np.maximum(0, -El - LD(1e-15))/slope                  # deleted part [l, z)
    z = np.minimum(z, r)
    good = z > l
    return float(np.sum(((z - l)/(l*z))[good])), int(good.sum()), float(np.sum((1/l + 1/z)[good]))
mass = 0.0; cells = 0; recip = 0.0
edges = [1.0]
while edges[-1] < Smax: edges.append(min(Smax, edges[-1] + 1_500_000))
for sa, sb in zip(edges, edges[1:]):
    m, c_, rc = chunk(sa, sb); mass += m; cells += c_; recip += rc
print('ideal prime mass over 1 <= s <= 12Q: %.15f from %d deleted cells (claimed lower bound 0.056623466468125); sum of reciprocal endpoints %.3f (claimed < 19.124 in their grouped form)  [%.0f s]' % (mass, cells, recip, time.time() - t0))
ln2 = mp.log(2)
def exponent(M, eps, recip_sum, N0bits=216):
    c2 = 4 - 7*w[1]
    N0 = mp.mpf(2)**N0bits
    Hmax = 12*Q//27
    err = eps*(mp.mpf(28)/27 + mp.mpf(6)/Q) + eps*recip_sum + ((100*Hmax + 3)*220 + 20)/N0
    c = c2 + (mp.mpf(28)/27 + mp.mpf(6)/Q - M + err)/ln2
    return (V + c)/(-U - c), c
for label, M, eps, rs, claim in (('their certified mass, eps 2.46e-12', mp.mpf('0.056623466468125'), mp.mpf('2.46e-12'), 200*(1 + (1 + mp.log(12*Q/27))/27), '4.052931321135'),
                                 ('my directly integrated mass, eps 2.46e-12', mp.mpf(mass), mp.mpf('2.46e-12'), recip, None),
                                 ('their mass, global eps 1.934e-8, reciprocal sum 19.124', mp.mpf('0.056623466468125'), mp.mpf('1.934e-8'), mp.mpf('19.124'), '4.052932674136')):
    nu, c = exponent(M, eps, rs)
    print('   %s: clearing rate c = %s, exponent %s %s' % (label, mp.nstr(c, 13), mp.nstr(nu, 14), ('(claimed %s)' % claim) if claim else ''))
print('   claimed c rounds up to 1.784808250772')
# unperturbed comparison (Round 13 limit) and bit loss
h = -U - mp.mpf('1.784808250772'); G = V + mp.mpf('1.784808250772')
print('   bit loss with N_start = 2^216: log2 of 62 + G(N_start+54) + 39G/h = %s (< 220)' % mp.nstr(mp.log(62 + G*(mp.mpf(2)**216 + 54) + 39*G/h, 2), 8))
