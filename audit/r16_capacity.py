# Round 16 pure/capacity: my own enumeration of primitive reflected {2,7} domains and the two Chebyshev lower bounds.
from math import gcd, lcm, log
from fractions import Fraction as Fr
import time
t0 = time.time(); CAP = 3000
def smooth27(n):
    i = j = 0
    while n % 2 == 0: n //= 2; i += 1
    while n % 7 == 0: n //= 7; j += 1
    return (i, j) if n == 1 else None
doms = []
for h in range(1, CAP + 1):
    pts = []
    for x in range(h + 1, 2*h):
        g = gcd(x, 2*h - x); a, b = x//g, (2*h - x)//g
        ea, eb = smooth27(a), smooth27(b)
        if ea is not None and eb is not None: pts.append((x, ea[0] - eb[0], ea[1] - eb[1]))
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            (x, a1, b1), (y, a2, b2) = pts[i], pts[j]
            if a1*b2 != b1*a2 and gcd(h, gcd(x, y)) == 1: doms.append((h, x, y))
print('primitive reflected domains h < x < y < 2h with both odds {2,7}-smooth, independent exponent vectors, h <= %d: %d (claimed 465); with h <= 1500: %d (claimed 304)  [%.0f s]' % (CAP, len(doms), sum(1 for d in doms if d[0] <= 1500), time.time() - t0))
vals = []
for h, x, y in doms:
    A = 2*h*lcm(2*h, h, x, y, 2*h - x, 2*h - y); top = h*h; bot = y*(2*h - y)
    assert A % top == 0 and A % bot == 0
    u, v = A//top, A//bot
    c1 = (top - bot)/4; c2 = (v - u)/(4*v)                  # bound1 = c1^rho/top (increasing iff c1 > 1), bound2 = v c2^rho (decreasing)
    # exact decision "inf over rho >= 1 of max(bound1, bound2) > t": compare logs with a safety margin and exact fallbacks
    if c1 <= 1: val = max(c1/top, v*c2) if False else None
    rho = (log(v) + log(top))/(log(c1) - log(c2))            # crossing
    if rho < 1: val = c1/top                                # bound1 already dominates at rho = 1
    else: val = v*c2**rho
    vals.append((val, (h, x, y), rho, c1))
assert all(c1 > 1 for _, _, _, c1 in vals)
vals.sort()
print('inf over D/n >= 1 of max(bound1, bound2): smallest six: %s' % [(round(vv, 4), d, round(r, 3)) for vv, d, r, _ in vals[:6]])
print('domains with value > 1.79: %d (claimed 461); > 1: %d; the others: %s' % (sum(1 for vv, *_ in vals if vv > 1.79), sum(1 for vv, *_ in vals if vv > 1), [(d, round(vv, 4)) for vv, d, r, _ in vals if vv <= 1.79]))
print('S = 3315 with endpoints 1755, 1768, 1785 is not in this family (its odds 9/8, 8/7, 7/6 involve 3): in list: %s' % any(2*h == 3315 for h, x, y in doms))
