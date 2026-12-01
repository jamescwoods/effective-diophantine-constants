# Round 13 component 2 (finite prime cover for the optimal-prefactor pi bound): independent re-implementation.
# Exact theta below 2^29 from my own sieve (long-double cumulative sums); published explicit bounds above.
# usage: picover13.py [zz|both] [mesh] [T]
import numpy as np, sys, time, math
mode = sys.argv[1] if len(sys.argv) > 1 else 'zz'
MESH = int(sys.argv[2]) if len(sys.argv) > 2 else 51200
T = int(sys.argv[3]) if len(sys.argv) > 3 else 2300
t0 = time.time(); CAP = 2**29
sv = np.ones(CAP//2, dtype=bool); sv[0] = False
for i in range(3, math.isqrt(CAP) + 1, 2):
    if sv[i//2]: sv[i*i//2::i] = False
primes = np.concatenate(([2], 2*np.nonzero(sv)[0] + 1)).astype(np.int64); del sv
cum = np.concatenate(([0.0], np.cumsum(np.log(primes.astype(np.float64)).astype(np.longdouble)))).astype(np.longdouble)
primes32 = primes
SAFE = 2e-3                                   # absolute safety on any table value
def theta_tab(x): return cum[np.searchsorted(primes32, x, side='right')]
# prime powers for psi below CAP
pp = []
for p in primes[primes <= math.isqrt(CAP)].tolist():
    q = p*p
    while q <= CAP: pp.append((q, math.log(p))); q *= p
pp.sort(); ppx = np.array([a for a, b in pp], dtype=np.int64); ppc = np.concatenate(([0.0], np.cumsum([b for a, b in pp])))
print('sieve ready: %d primes, theta(2^29) = %.4f, %d proper prime powers  [%.0f s]' % (len(primes), float(cum[-1]), len(pp), time.time() - t0), flush=True)
D8 = 1.93378e-8
def theta_up(x):
    x = np.asarray(x, dtype=np.int64); out = np.empty(x.shape, dtype=np.longdouble)
    m = x < CAP
    out[m] = theta_tab(x[m]) + SAFE
    xx = x[~m].astype(np.longdouble); out[~m] = xx*(1 + D8)
    return out
def theta_lo(x):
    x = np.asarray(x, dtype=np.int64); out = np.empty(x.shape, dtype=np.longdouble)
    m = x < CAP
    out[m] = theta_tab(x[m]) - SAFE
    xx = x[~m].astype(np.longdouble)
    den = np.where(x[~m] >= 2**44, 1e6, np.where(x[~m] >= 2**37, 125000.0, 9000.0))
    out[~m] = np.maximum(xx*(1 - 1/den), xx*(1 - D8) - 2.3662*np.sqrt(xx))
    return out
def psi_up(x):
    if x < CAP:
        return float(theta_tab(np.array([x]))[0]) + float(ppc[np.searchsorted(ppx, x, side='right')]) + SAFE
    return min(x*(1 + D8) + 1.4262*math.sqrt(x), x*(1 + D8) + 0.94*math.sqrt(x))
LN2 = math.log(2)
hs = np.arange(T, dtype=np.int64)
def zz_sample(n):
    sq = max(37, math.isqrt(4*n + 10))
    lo = (3*n)//(3*hs + 2); hi = (2*n)//(2*hs + 1)
    keep = hi > sq
    lo = np.maximum(lo[keep], sq); hi = hi[keep]
    term = theta_lo(hi) - theta_up(lo)
    dele = float(np.sum(term[term > 0]))
    c = psi_up(4*n + 10) - dele - ((5*n)//2)*LN2
    return 9.992034*n + c + 100, 3.5247729*n - c - 100
def bai_sample(a):
    c = (5570*a + 1856)//1857; d = max(c, 2*(5*a - c) + 4)
    low = max(math.isqrt(d), 37, a//T)
    ks = np.arange(1, 2*a//max(low, 1) + 3, dtype=np.int64); ms = np.arange(1, c//max(low, 1) + 3, dtype=np.int64)
    bp = np.unique(np.concatenate(((2*a)//ks, c//ms, [d, low])))
    bp = bp[(bp >= low) & (bp <= d)]
    hi = bp[1:][::-1]; bot = bp[:-1][::-1]                     # intervals (bot, hi], descending
    u = (2*a)//hi; v = c//hi
    w = 2*((u + 1)//2 + 2*u - v) - 1
    ok = w > 0
    cut = np.where(ok, np.maximum(bot, (2*(5*a - c + 8))//np.maximum(w, 1)), hi)
    ok &= cut < hi
    tl = theta_lo(hi[ok]); tu = theta_up(cut[ok])
    dele = float(np.sum(np.maximum(tl - tu, 0)))
    # merged joints (cut_i == hi_{i+1}, both valid): add back the two-sided loss at the shared endpoint
    hi_ok = hi[ok]; cut_ok = cut[ok]
    if len(hi_ok) > 1:
        joint = cut_ok[:-1] == hi_ok[1:]
        xj = hi_ok[1:][joint]
        if len(xj): dele += float(np.sum(theta_up(xj) - theta_lo(xj)))
    clear = psi_up(d) - dele - ((20*a - 5*c)//2)*LN2
    k = 5570.0/1857.0
    return a*k*3.331943987 + clear + 100, a*k*1.1745439412 - clear - 100
samples = []
n = 2**26//13; END = 2**49; cnt = 0
while n <= END:
    g, v = zz_sample(n); samples.append((g, v, n, 0))
    if mode == 'both':
        g, v = bai_sample(n); samples.append((g, v, n, 1))
    n += max(1, n//(MESH if n < 2**34 else MESH//2)); cnt += 1
    if cnt % 50000 == 0: print('  %d indices, n = %d  [%.0f s]' % (cnt, n, time.time() - t0), flush=True)
samples.sort()
cur = 2**26*LN2*(1 - 1e-15); worst = 0; wn = None; kept = [0, 0]
for g, v, n, k in samples:
    if v > cur:
        r = g/cur
        if r > worst: worst = r; wn = (n, k)
        cur = v; kept[k] += 1
print('mode %s T=%d mesh=1/%d: %d samples, records %d (ZZ %d, Bai-ceiling %d), max linear exponent %.7f attained near n=%d (schedule %d), final ln q >= %.6e  [%.0f s]'
      % (mode, T, MESH, len(samples), sum(kept), kept[0], kept[1], worst, wn[0], wn[1], cur, time.time() - t0), flush=True)
np.save('cover_%s.npy' % mode, np.array(samples))
