# Round 13 component 3: perturbation no-go, exact local loss of prime-window mass.  My own code.
from fractions import Fraction as Fr
from math import floor, ceil
from itertools import combinations
import random, time
t0 = time.time()
def fr(x): return x - floor(x)
def area(a, b, c, al, be, d, v):
    """Lebesgue measure of {x in [0,1): {cx} - {ax + 1/2 + al v} - 2{bx + be v} > d v}"""
    s = c - a - 2*b; assert s < 0
    sa = Fr(1, 2) + al*v; sb = be*v
    bp = {Fr(0), Fr(1)} | {Fr(k, c) for k in range(1, c)}
    bp |= {x for m in range(floor(sa), ceil(a + sa) + 1) if 0 < (x := (m - sa)/a) < 1}
    bp |= {x for m in range(floor(sb), ceil(b + sb) + 1) if 0 < (x := (m - sb)/b) < 1}
    bp = sorted(bp); tot = Fr(0); zero_ends = 0; cells = 0
    for l, r in zip(bp, bp[1:]):
        mid = (l + r)/2
        g = fr(c*mid) - fr(a*mid + sa) - 2*fr(b*mid + sb) - d*v
        x0 = mid + g/(-s)                     # zero of the affine branch
        if x0 > l:
            cells += 1; tot += min(r, x0) - l; zero_ends += (x0 < r)
    return tot, cells, zero_ends
F0 = {}
def loss(a, b, c, al, be, d):
    al, be, d = Fr(al), Fr(be), Fr(d)
    if (a, b, c) not in F0: F0[(a, b, c)] = area(a, b, c, Fr(0), Fr(0), Fr(0), Fr(0))[0]
    scale = 1 + abs(al) + abs(be) + abs(d)
    v1 = Fr(1, 2**50)/scale; v2 = v1/2
    L1 = (F0[(a, b, c)] - area(a, b, c, al, be, d, v1)[0])/v1
    L2 = (F0[(a, b, c)] - area(a, b, c, al, be, d, v2)[0])/v2
    assert L1 == L2, 'not affine at this scale'
    return L1
a, b, c = 1857, 3714, 5570; s = c - a - 2*b
A0, cells, zero_ends = area(a, b, c, Fr(0), Fr(0), Fr(0), Fr(0))
print('Bai window: measure %s = %.9f, %d cells, of which %d end at a zero crossing (claimed 1,115); slope %d' % (A0, float(A0), cells, zero_ends, s))
print('L(0,0,1): Bai %s (claimed 223/743 = %s), ZZ %s (claimed 0)' % (loss(a, b, c, 0, 0, 1), Fr(1115, 3715), loss(1, 2, 3, 0, 0, 1)))
# the six lines where two endpoint velocities coincide (d = 1): coefficients (u, w, k) of u*alpha + w*beta + k = 0
lines = [(Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(1), Fr(2), Fr(1)), (Fr(b), Fr(-a), Fr(0)), (Fr(s + a), Fr(2*a), Fr(a)), (Fr(b), Fr(2*b + s), Fr(b))]
pts = set()
for (u1, w1, k1), (u2, w2, k2) in combinations(lines, 2):
    det = u1*w2 - u2*w1
    if det: pts.add(((w1*k2 - w2*k1)/det, (u2*k1 - u1*k2)/det))
vals = sorted((loss(a, b, c, al, be, 1), al, be) for al, be in pts)
print('%d distinct vertices; L there: %s' % (len(pts), ', '.join('L(%s,%s)=%s' % (al, be, L) for L, al, be in vals)))
rays = set()
for u, w, k in lines:
    m = max(abs(u), abs(w)); rays |= {(w/m, -u/m), (-w/m, u/m)}
rs = sorted(loss(a, b, c, al, be, 0) for al, be in rays)
print('%d ray directions; L(direction, d=0) ranges over [%s, %s] (all >= 0: %s)' % (len(rays), rs[0], rs[-1], rs[0] >= 0))
best = vals[0]
print('minimum over vertices: %s at (alpha, beta) = (%s, %s); claimed 928/3095 at (-1/5, -2/5); 928/3095 = %.6f > 1/6' % (best[0], best[1], best[2], 928/3095))
# random sampling of directions as a blunt test of the piecewise-affine minimisation
rng = random.Random(5); low = None
for i in range(120):
    al = Fr(rng.randint(-3000, 3000), 1000); be = Fr(rng.randint(-3000, 3000), 1000)
    if i < 40: al = Fr(-1, 5) + Fr(rng.randint(-50, 50), 10**4); be = Fr(-2, 5) + Fr(rng.randint(-50, 50), 10**4)
    L = loss(a, b, c, al, be, 1)
    if low is None or L < low[0]: low = (L, al, be)
print('120 random directions (40 of them near the claimed minimiser): smallest L = %.9f at (%s, %s); never below 928/3095: %s  [%.0f s]' % (float(low[0]), low[1], low[2], low[0] >= Fr(928, 3095), time.time() - t0))
# the stationary cubic
cub = lambda y: 3715*y**3 - 232119*y**2 - 928475*y - 1160625
Q = lambda y: y*y + 6*y + 25
chk = lambda y: -(a*Q(y)*(25 - y) + b*y*(2*y + 6)*(25 - y) + c*y*Q(y))
assert all(cub(y) == chk(y) for y in range(-5, 6))
print('stationary cubic of the Bai profile is 3715y^3 - 232119y^2 - 928475y - 1160625 (identity checked at 11 points); residues mod 13 at y=0..12: %s -> no root, leading coefficient %d mod 13, so irreducible' % ([cub(y) % 13 for y in range(13)], 3715 % 13))
alt = lambda y: 3715*y**3 - 232119*y**2 + 928475*y - 1160625
print('   (the variant with +928475y, as typed in the request, is not the stationary cubic; its residues mod 13: %s)' % [alt(y) % 13 for y in range(13)])
