# Round 15 prime7: adversarial sampling of the bare endpoint-only score U + C - A on the four endpoint sets.
import numpy as np, random, time
from math import log
t0 = time.time()
def vp(n, p):
    e = 0
    while n % p == 0: n //= p; e += 1
    return e
def score(ends, w, S=3000):
    w = np.array(w, dtype=float); T = w.sum()
    xs = np.concatenate([np.linspace(a, b, 4002)[1:-1] for a, b in zip(ends, ends[1:])])
    g = sum(wi*np.log(np.abs(xs - e)) for wi, e in zip(w, ends)) - np.log(xs)
    U = g.max()
    C = max(1.0, T - 1.0)
    for p in (2, 3, 7):
        r = max(vp(e, p) for e in ends)
        C += max(0.0, r - sum(wi*vp(e, p) for wi, e in zip(w, ends)))*log(p)
    # A = integral over s > 0 of 1[sum {w_i s} < {s}] ds/s^2 ; exact on [0, S], tail <= 1/S
    bp = [np.arange(1, S + 1, dtype=float)] + [np.arange(1, int(wi*S) + 2)/wi for wi in w if wi > 1e-9]
    bp = np.unique(np.concatenate(bp)); bp = bp[bp <= S]
    bp = np.concatenate(([0.0], bp)); l, r_ = bp[:-1], bp[1:]; mid = (l + r_)/2
    fr = lambda x: x - np.floor(x)
    Emid = sum(fr(wi*mid) for wi in w) - fr(mid); sl = T - 1.0
    El = Emid - sl*(mid - l)
    if sl > 1e-12: z = np.minimum(r_, l + np.maximum(0.0, -El)/sl); lo_ = l
    elif sl < -1e-12: lo_ = np.maximum(l, l + np.maximum(0.0, El)/(-sl)); z = r_
    else: lo_ = l; z = np.where(Emid < 0, r_, l)
    ok = (z > lo_) & (lo_ > 0)
    A = float(np.sum(1/lo_[ok] - 1/z[ok]))
    return U + C - A, U + C - A - 1.0/S          # value with A truncated (upper for the score), and a lower bound for the score
rng = random.Random(77)
for ends, bound in (((21, 24, 27, 28), .015), ((54, 56, 63, 72), .012), ((56, 63, 72, 84), .040), ((54, 56, 63, 64), .400)):
    best = (9e9, None)
    for it in range(4000):
        T = rng.choice((1.0, 1.0 + rng.random(), 1 + 3*rng.random()**2)); raw = [rng.random()**rng.choice((1, 3)) for _ in range(4)]
        w = [T*x/sum(raw) for x in raw]
        v = score(ends, w, 300)[1]
        if v < best[0]: best = (v, w)
    cur = best
    for stp in (.05, .02, .01, .004, .0015, .0005):
        for it in range(300):
            w = [max(0.0, x + rng.uniform(-stp, stp)) for x in cur[1]]
            if sum(w) < 1: continue
            v = score(ends, w, 300)[1]
            if v < cur[0]: cur = (v, w)
    hi_, lo_ = score(ends, cur[1], 20000)
    print('endpoints %s: smallest score found: in [%.5f, %.5f] at weights %s (sum %.4f); certified lower bound %.3f  %s  [%.0f s]' % (ends, lo_, hi_, [round(x, 4) for x in cur[1]], sum(cur[1]), bound, 'no counterexample' if lo_ > bound else 'BELOW THE CLAIMED BOUND', time.time() - t0), flush=True)
