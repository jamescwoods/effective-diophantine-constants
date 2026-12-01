# Round 12, ln 2 optimal-prefactor cover: independent re-implementation with my own sieve (exact theta below 2^29),
# then element-by-element comparison with the archive program's samples (dumped by a patched copy).
import numpy as np, sys, time, math
from itertools import permutations
t0 = time.time(); CAP = 2**29
sv = np.ones(CAP//2, dtype=bool); sv[0] = False
for i in range(3, math.isqrt(CAP) + 1, 2):
    if sv[i//2]: sv[i*i//2::i] = False
primes = np.concatenate(([2], 2*np.nonzero(sv)[0] + 1)).astype(np.int64); del sv
cum = np.concatenate(([0.0], np.cumsum(np.log(primes.astype(np.float64)).astype(np.longdouble))))
SAFE = 2e-3
def theta_tab(x): return cum[np.searchsorted(primes, x, side='right')]
pp = []
for p in primes[primes <= math.isqrt(CAP)].tolist():
    q = p*p
    while q <= CAP: pp.append((q, math.log(p))); q *= p
pp.sort(); ppx = np.array([a for a, b in pp], dtype=np.int64); ppc = np.concatenate(([0.0], np.cumsum([b for a, b in pp])))
D8 = 1.93378e-8
def theta_up(x):
    x = np.asarray(x, dtype=np.int64); out = np.empty(x.shape, dtype=np.longdouble); m = x < CAP
    out[m] = theta_tab(x[m]) + SAFE; xx = x[~m].astype(np.longdouble); out[~m] = xx*(1 + D8); return out
def theta_lo(x):
    x = np.asarray(x, dtype=np.int64); out = np.empty(x.shape, dtype=np.longdouble); m = x < CAP
    out[m] = theta_tab(x[m]) - SAFE; xx = x[~m].astype(np.longdouble)
    den = np.where(x[~m] >= 2**44, 1e6, np.where(x[~m] >= 2**37, 125000.0, 9000.0))
    out[~m] = np.maximum(xx*(1 - 1/den), xx*(1 - D8) - 2.3662*np.sqrt(xx)); return out
def psi_up(x):
    if x < CAP: return float(theta_tab(np.array([x]))[0]) + float(ppc[np.searchsorted(ppx, x, side='right')]) + SAFE
    return min(x*(1 + D8) + 1.4262*math.sqrt(x), x*(1 + D8) + 0.94*math.sqrt(x))
LN2 = math.log(2)
smallp = primes[primes <= 23171]; smalllog = np.log(smallp.astype(np.float64))
perms = list(permutations([0, 1, 2]))
WIN = [(1, 6, 3, 7), (1, 2, 5, 7), (3, 4, 6, 7)]
def sample(n, tmax=1250):
    T = min(tmax, 1 + math.isqrt(n//7)); sq = math.isqrt(7*n)
    h = np.arange(T, dtype=np.int64); dele = 0.0
    for ln_, ld, rn, rd in WIN:
        lo = (n*rd)//(h*rd + rn); hi = (n*ld)//(h*ld + ln_)
        keep = hi > sq
        if keep.any():
            term = theta_lo(hi[keep]) - theta_up(np.maximum(lo[keep], sq))
            dele += float(np.sum(term[term > 0]))
    if n <= 2**26:
        ps = smallp[smallp <= sq]
        val = {d: np.zeros(len(ps), dtype=np.int64) for d in range(3, 8)}
        pk = ps.copy(); alive = np.ones(len(ps), dtype=bool)
        while alive.any():
            for d in range(3, 8): val[d][alive] += (d*n)//pk[alive]
            alive &= pk <= (7*n)//ps
            pk = np.where(alive, pk*ps, pk)
        d0 = val[3] + val[5] + val[7]
        mx = d0.copy()
        for pm in perms: mx = np.maximum(mx, val[3 + pm[0]] + val[4 + pm[1]] + val[5 + pm[2]])
        dele += float(np.sum((mx - d0)*smalllog[:len(ps)])) - 1e-6
    c = psi_up(7*n) - dele - n*LN2
    return 20.070258138*n + c + 22 + 3*(1 + n).bit_length(), 9.6168819473*n - c - 33 - 21*(1 + 8*n).bit_length()
samples = []; n = 2**25//13; END = 2**48; cnt = 0
while n <= END:
    g, v = sample(n); samples.append((g, v, n))
    n += max(1, n//(16384 if n < 2**34 else 8192)); cnt += 1
    if cnt % 50000 == 0: print('  %d samples, n = %d  [%.0f s]' % (cnt, n, time.time() - t0), flush=True)
arr = np.array(samples); np.save('ln2cover_mine.npy', arr)
order = np.argsort(arr[:, 0]); cur = 2**25*LN2*(1 - 1e-15); worst = 0; wn = 0; kept = 0
for g, v, n in arr[order]:
    if v > cur:
        if g/cur > worst: worst = g/cur; wn = n
        cur = v; kept += 1
print('my cover: %d samples, %d records, max linear exponent %.7f near n = %d, final ln q >= %.6e (claimed 223791 / 222447 / 2.5757345 / n = 2883552 / 2.337487e15)  [%.0f s]' % (len(arr), kept, worst, wn, cur, time.time() - t0))
if len(sys.argv) > 1:
    th = np.fromfile(sys.argv[1], dtype=np.float64).reshape(-1, 3)
    assert np.array_equal(th[:, 2], arr[:, 2])
    dG = th[:, 0] - arr[:, 0]; dV = arr[:, 1] - th[:, 1]
    print('element-by-element: their G - my G: min %.3f (max rel %.2e); my V - their V: min %.3f ; samples where their bound is on the unsafe side of mine: %d of %d' % (dG.min(), (dG/arr[:, 0]).max(), dV.min(), int(((dG < 0) | (dV < 0)).sum()), len(th)))
