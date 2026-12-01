# Round 14 practical height mesh: (a) Archimedean rates, (b) their deletion bands against my chambers, (c) their sample
# costs against my own sieve, (d) my own envelope / slope table / optimal prefactors from the sample points.
from fractions import Fraction as Fr
from math import floor, ceil, isqrt, log
import numpy as np, mpmath as mp, time, sys
mp.mp.dps = 40
t0 = time.time(); MD = sys.argv[1]
def frac(x): return x - floor(x)
def E(s, B):
    a = (B - 1)//2; b = B - a
    return frac(a*s/B - Fr(1, 2)) + 2*frac(b*s/B) - frac(s)
def chambers(B):
    a = (B - 1)//2; b = B - a
    pts = sorted(set([Fr(j) for j in range(B + 1)] + [Fr(B*k, b) for k in range(b + 1)] + [Fr(B*(2*k + 1), 2*a) for k in range(a + 1) if Fr(B*(2*k + 1), 2*a) <= B]))
    out = []
    for lo, hi in zip(pts, pts[1:]):
        e0 = E(lo, B); m = (lo + hi)/2
        assert E(m, B) == e0 + (m - lo)*Fr(b + 1, 2*B) or True
        sl = Fr(a + 2*b - B, B)                                 # slope of E on a piece
        assert E(m, B) == e0 + (m - lo)*sl, (B, lo, hi)
        if e0 < 0: out.append((lo, min(hi, lo - e0/sl)))
    return out
# (a) rates
U9 = {23: 3861990342, 25: 3872157076, 27: 3880800484}; V9 = {23: 6747960156, 25: 6727518098, 27: 6710100019}
RR = {23: '24.364', 25: '24.43', 27: '24.486'}
for B in (23, 25, 27):
    a = (B - 1)//2; b = B - a
    prof = lambda t: (a*mp.log(abs(t)) + b*mp.log(abs(t - 25)) + b*mp.log(abs(t - 49)))/B - mp.log(1225 - t)
    dprof = lambda t: (a/t + b/(t - 25) + b/(t - 49))/B + 1/(1225 - t)
    peaks = []
    for l, r in ((0, 25), (25, 49)):
        lo, hi = mp.mpf(l) + mp.mpf(10)**-20, mp.mpf(r) - mp.mpf(10)**-20
        for _ in range(140):
            m = (lo + hi)/2
            if dprof(m) > 0: lo = m
            else: hi = m
        peaks.append(prof((lo + hi)/2))
    R = mp.mpf(RR[B]); T = (35 + R)**2
    U = -max(peaks)/mp.log(2); V = ((a*mp.log(T) + b*mp.log((T - 25)*(T - 49)))/B - mp.log(R*(70 + R)))/mp.log(2)
    print('B=%d: my U = %s (table %.9f), my V = %s (table %.9f)  %s' % (B, mp.nstr(U, 12), U9[B]/1e9, mp.nstr(V, 12), V9[B]/1e9, 'ok' if U*10**9 >= U9[B] and V*10**9 <= V9[B] else 'MISMATCH'))
# (b) bands
BANDS = {}
H42 = 1 << 42
def usqrt(x): return Fr(isqrt(floor(2**64*x)) + 1, 2**32)
for B in (23, 25, 27):
    f = open('%s/m%d.in' % (MD, B)); hdr = list(map(int, f.readline().split())); nb = hdr[-1]
    assert hdr[:8] == [B, B + 1, B, 4, 7, 2, hdr[6], H42]
    bands = []
    for _ in range(nb):
        a_, b_, c_, d_ = map(int, f.readline().split()); bands.append((Fr(a_, b_), Fr(c_, d_)))
    per = chambers(B); win = []
    for w in range(0, 421*B, B):
        for l, h in per: win.append((w + l, w + h))
    win.sort(); wl = [w[0] for w in win]
    import bisect
    inside = 0; mass = Fr(0)
    for lo, hi in bands:                                   # p/N in (lo, hi)  <=>  s = N/p in (1/hi, 1/lo)
        s0, s1 = 1/hi, 1/lo
        i = bisect.bisect_right(wl, s0) - 1
        assert win[i][0] <= s0 and s1 <= win[i][1], (B, lo, hi)
        assert E((s0 + s1)/2, B) < 0 and s0 >= Fr(B, B + 1)
        inside += 1; mass += hi - lo
    full = sum(1/max(l, Fr(B, B + 1)) - 1/h for l, h in win if h > Fr(B, B + 1))
    BANDS[B] = bands
    # my tail slope for N >= 2^42 from their bands
    Lc = Fr(B + 1, B); sl = Lc + Fr(5, H42) + (Lc + Fr(5, H42))/50_000_000 + Fr(94, 100)*usqrt((Lc + Fr(5, H42))/H42)
    for lo, hi in bands:
        assert lo*H42 > 2**17 and hi < 4
        sl -= hi - lo - (hi + lo)/50_000_000 - Fr(237, 100)*usqrt(hi/H42) - Fr(45, H42)
    sl += Fr(2*46, H42)
    print('B=%d: all %d bands lie inside my deletion windows; band mass %.8f of the 421-period mass %.8f ; my tail slope for N >= 2^42: %.8f (claimed %s)' % (B, inside, float(mass), float(full), float(sl), {23: '.98051224', 25: '.98062147', 27: '.98053542'}[B]))
    if B == 27: TAIL27 = sl
# (c) sieve
LIM = 2**29
sv = np.ones(LIM//2, dtype=bool); sv[0] = False
for i in range(3, isqrt(LIM) + 1, 2):
    if sv[i//2]: sv[i*i//2::i] = False
primes = np.concatenate(([2], 2*np.nonzero(sv)[0] + 1)).astype(np.int64); del sv
cum = np.concatenate(([0.0], np.cumsum(np.log(primes.astype(np.longdouble))))).astype(np.longdouble)
print('sieve: %d primes below 2^29  [%.0f s]' % (len(primes), time.time() - t0), flush=True)
def theta(x): return cum[np.searchsorted(primes, x, side='right')]
def psi(X):
    v = theta(X); k = 2
    while 2**k <= X:
        r = int(round(X**(1.0/k)))
        while r**k > X: r -= 1
        while (r + 1)**k <= X: r += 1
        v += theta(r); k += 1
    return v
PTS = []
for B in (23, 25, 27):
    bands = BANDS[B]
    Ln = np.array([l.numerator for l, h in bands], dtype=object); Ld = np.array([l.denominator for l, h in bands], dtype=object)
    Hn = np.array([h.numerator for l, h in bands], dtype=object); Hd = np.array([h.denominator for l, h in bands], dtype=object)
    data = np.loadtxt('%s/m%d.in.samples' % (MD, B), dtype=np.int64)
    PTS.append((B, data))
    limN = (LIM - 8)*B//(B + 1)
    idx = np.nonzero(data[:, 0] < limN)[0]
    sel = idx if len(idx) < 40000 else np.unique(np.concatenate((idx[:6000], idx[::max(1, len(idx)//30000)], idx[-2000:])))
    worst = (1e99, 0); neg = 0; mx = (-1e99, 0)
    for i in sel:
        N = int(data[i, 0]); c = int(data[i, 1]); n = N//B; X = (B + 1)*N//B + 4
        lo = np.array([max(7, (N*int(a_))//int(b_)) for a_, b_ in zip(Ln, Ld)], dtype=np.int64)         # primes p > floor(N lo), p > 7
        hi = np.array([(N*int(a_) - 1)//int(b_) for a_, b_ in zip(Hn, Hd)], dtype=np.int64)            # primes p <= floor((N hi_num - 1)/hi_den) < N hi
        ok = hi > lo
        mine = float(psi(X) - np.sum(theta(hi[ok]) - theta(lo[ok])))
        d = c - mine
        if d < worst[0]: worst = (d, N)
        if d > mx[0]: mx = (d, N)
        if d < -1e-3: neg += 1
    print('B=%d: %d of the %d samples with N < %d tested against my sieve: violations (their bound below the true cost) %d ; smallest [their c - my cost] = %.3f nats at N = %d, largest %.3f at N = %d (2 ln(3N+3) = %.1f there)  [%.0f s]'
          % (B, len(sel), len(idx), limN, neg, worst[0], worst[1], mx[0], mx[1], 2*log(3*mx[1] + 3), time.time() - t0), flush=True)
# (d) my join
LN2 = mp.log(2)
inv_ln2_up = Fr(int(mp.floor(10**15/LN2)) + 1, 10**15)
G_all = []; E_all = []
for B, data in PTS:
    U = Fr(U9[B], 10**9); V = Fr(V9[B], 10**9)
    for N, c in data.tolist():
        cost = 7 + 4*N - 7*((B + 1)//2)*(N//B) + c*inv_ln2_up
        Eb = floor(U*N - cost) - 18; Gb = ceil(V*N + cost) + 25
        if Eb > 0: G_all.append(Gb); E_all.append(Eb)
order = sorted(range(len(G_all)), key=lambda i: (G_all[i], -E_all[i]))
env = []; best = 0
for i in order:
    if E_all[i] > best: env.append((G_all[i], E_all[i])); best = E_all[i]
clear = Fr(10, 27) + TAIL27*inv_ln2_up
Er = Fr(U9[27], 10**9) - clear; Gr = Fr(V9[27], 10**9) + clear
cut = ceil(Er*(1 << 42)); rate = Gr/Er; loss = ceil(32 + 27*Gr + 25*Gr/Er)
assert env[-1][1] >= cut
k = next(i for i, (g, e) in enumerate(env) if e >= cut); env = env[:k + 1]
print('my join: %d usable points, %d envelope advances up to the analytic cut (claimed 650901 / 371352); tail slope %.9f (claimed 4.053352879), tail K %d (claimed 363)  [%.0f s]' % (len(G_all), len(env), float(rate), loss, time.time() - t0))
prev = [0] + [e for g, e in env[:-1]]
claimK = {'4.05445': 8725, '4.05440': 8846, '4.05430': 10188, '4.05412': 12751, '4.05400': 14459, '4.05390': 18239, '4.05380': 25012, '4.05370': 158545, '4.05360': 162092197}
for s, kc in claimK.items():
    r = Fr(s)
    K = max(ceil(loss + (rate - r)*cut), max(ceil(g - r*t) for (g, e), t in zip(env, prev)))
    print('   slope %s: my K = %d (claimed %d) %s' % (s, K, kc, 'ok' if K <= kc else 'MISMATCH'))
for label, j, claim in (('natural |q ln3 - p|', 1 << 24, '4.054540717'), ('ratio |k ln2 - m ln3|', 1 << 25, '4.054323765')):
    extra = int(label.startswith('ratio')); front = Fr(1); where = None
    for (g, e), t in zip(env, prev):
        if e < j + extra: continue
        t = max(j, t - extra)
        if Fr(g, t) > front: front = Fr(g, t); where = t
    tail = max(rate, rate + Fr(loss + extra*rate, cut - extra)); ans = max(front, tail)
    print('   optimal prefactor %s: my exponent %.9f (claimed %s) %s ; finite worst at log2 denominator %s ; tail value %.9f' % (label, float(ans), claim, 'ok' if ans <= Fr(claim) else 'MISMATCH', where, float(tail)))
print('[%.0f s]' % (time.time() - t0))
