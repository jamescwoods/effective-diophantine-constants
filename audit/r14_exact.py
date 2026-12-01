# Round 14 (a): simultaneous exactness, the p = 11 failure example, rank 4 on [36,40,45,48], Kummer saturation.  My own code.
from fractions import Fraction as Fr
from math import comb, lcm, gcd, isqrt, log
from itertools import product
import random, time
t0 = time.time()
# ---- 1. d-node theorem by brute force over F_p
def polymul(f, g, p):
    r = [0]*(len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for k, b in enumerate(g): r[i + k] = (r[i + k] + a*b) % p
    return r
def exact_all(nodes, mult, p, moments):
    H = [1]
    for c, r in zip(nodes, mult):
        for _ in range(r): H = polymul(H, [(-c) % p, 1], p)
    # X^j H has a rational primitive iff every coefficient at an exponent = -1 mod p vanishes
    return [all(H[e - j] == 0 for e in range(p - 1, len(H) + j, p) if 0 <= e - j < len(H)) for j in range(moments)]
for p, nodes in ((5, [0, 1, 2]), (7, [0, 1, 2, 3]), (7, [1, 3, 4, 6]), (11, [0, 25, 49, 1225]), (7, [0, 36, 40, 45, 48]), (11, [0, 36, 40, 45, 48])):
    d = len(nodes); assert len({c % p for c in nodes}) == d
    cnt = 0; viol = 0; onefewer = None
    for mult in product(range(p), repeat=d):
        ex = exact_all(nodes, mult, p, d - 1)
        if all(ex): cnt += 1
        viol += (all(ex) != (sum(mult) <= p - d))
        if onefewer is None and all(ex[:-1]) and not ex[-1] and sum(mult) == p: onefewer = mult
    print('p=%d nodes %s: %d multiplicity vectors, all d-1 moments exact for %d (binom(p,d) = %d), criterion sum r_i <= p-d wrong in %d cases; a sum-p vector exact for d-2 moments only: %s'
          % (p, nodes, p**d, cnt, comb(p, d), viol, onefewer))
print('   claimed controls: (1,1,5,4) at reflected nodes mod 11: %s ; (1,6,2,4,2) at unreflected nodes mod 11: %s' % (exact_all([0, 25, 49, 1225], (1, 1, 5, 4), 11, 3), exact_all([0, 36, 40, 45, 48], (1, 6, 2, 4, 2), 11, 4)))
# ---- 2. reflected profile (a,b1,b2;B): exact moments
def pmul(f, g):
    r = [0]*(len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for k, b in enumerate(g): r[i + k] += a*b
    return r
def ppow(f, e):
    r = [1]
    while e:
        if e & 1: r = pmul(r, f)
        e >>= 1
        if e: f = pmul(f, f)
    return r
def refl_moments(a, b1, b2, B, n, j):
    N = B*n
    num = pmul(pmul(ppow([-35, 1], 2*(a*n + j)), ppow(pmul([-30, 1], [-40, 1]), b1*n)), ppow(pmul([-28, 1], [-42, 1]), b2*n))
    den = ppow([0, 70, -1], N + 1)
    rem = num[:]; dq = len(num) - len(den); W = [0]*(dq + 1) if dq >= 0 else []
    for k in range(dq, -1, -1):
        c = rem[k + len(den) - 1]*den[-1]; W[k] = c            # den leading coefficient is +-1
        if c:
            for i, d_ in enumerate(den): rem[k + i] -= c*d_
    ser = [Fr(comb(N + i, i), 70**(N + 1 + i)) for i in range(N + 1)]
    ah = {h: sum(num[l]*ser[N + 1 - h - l] for l in range(min(len(num), N + 2 - h))) for h in range(1, N + 2)}
    def prim(x):
        x = Fr(x)
        return sum(Fr(c, i + 1)*x**(i + 1) for i, c in enumerate(W)) + sum(ah[h]/(h - 1)*(-x**(1 - h) + (70 - x)**(1 - h)) for h in range(2, N + 2))
    return ah[1], prim(40) - prim(35), prim(42) - prim(40)
def frac(x): return x - (x.numerator//x.denominator)
def Efun(a, b1, b2, B, n, p):
    s = Fr(B*n, p)
    return frac(a*s/B - Fr(1, 2)) + frac(b1*s/B) + frac(b2*s/B) - frac(s)
def vp(q, p):
    v = 0; nu, de = q.numerator, q.denominator
    if nu == 0: return 10**9
    while nu % p == 0: nu //= p; v += 1
    while de % p == 0: de //= p; v -= 1
    return v
a, b1, b2, B, n, p = 3, 1, 2, 4, 2, 11
E = Efun(a, b1, b2, B, n, p); rows = [refl_moments(a, b1, b2, B, n, j) for j in range(3)]
cut = max(B*n, 2*(a + b1 + b2 - B)*n + 3)
print('(3,1,2;4), n=2, p=11: 2pE = %s ; lcm cutoff %d (11 appears once); rational part of the third moment on [35,40] = %s ; 11-adic valuations of the nine entries: %s'
      % (2*p*E, cut, rows[2][1], [[vp(v, 11) for v in r] for r in rows]))
print('   claimed: 2pE = -3 and third-moment rational part -1155138547772822027596245875/45416448 (denominator divisible by 11: %s)' % (45416448 % 11 == 0))
# criterion test on many small reflected profiles: 2pE < -3  <=>  all three moments p-integral beyond the lcm (bare profiles, p > 7, p^2 > cutoff)
agree = dis = tot = 0; examples = []
for (a, b1, b2, B) in ((3, 1, 2, 4), (2, 2, 1, 3), (1, 1, 1, 2), (3, 3, 2, 5), (2, 3, 3, 5), (4, 3, 4, 7), (5, 6, 5, 11)):
    for n in range(1, 7 if B <= 5 else 4):
        rows = [refl_moments(a, b1, b2, B, n, j) for j in range(3)]
        cut = max(B*n, 2*(a + b1 + b2 - B)*n + 3)
        for p in range(11, cut + 1):
            if any(p % q == 0 for q in range(2, isqrt(p) + 1)) or p*p <= cut: continue
            crit = 2*p*Efun(a, b1, b2, B, n, p) < -3
            removable = all(vp(v, p) >= 0 for r in rows for v in r)
            tot += 1; agree += (crit == removable)
            if crit and not removable: dis += 1
            if removable and not crit and len(examples) < 4: examples.append((a, b1, b2, B, n, p))
print('bare reflected profiles: %d (profile, n, p) tests; criterion 2pE < -3 equals true removability in %d; criterion admits a non-removable prime in %d cases; removable-but-not-exact examples: %s  [%.0f s]' % (tot, agree, dis, examples, time.time() - t0))
# ---- 3. four moments on [36,40,45,48]: rank 4 and clearing
Epts = (36, 40, 45, 48)
def four_rows(w, B, n, aux=()):
    N0 = [1]
    for e, wi in zip(Epts, w): N0 = pmul(N0, ppow([-e, 1], wi*n))
    for pol, ex in aux: N0 = pmul(N0, ppow(pol, ex))
    h = B*n; D = len(N0) - 1
    assert 0 <= h <= D + 3
    rows = []
    for j in range(4):
        A = N0[h - j] if 0 <= h - j <= D else 0
        r = []
        for e1, e2 in zip(Epts, Epts[1:]):
            r.append(sum(Fr(c)*(Fr(e2)**(t + j - h) - Fr(e1)**(t + j - h))/(t + j - h) for t, c in enumerate(N0) if t + j - h != 0))
        rows.append([Fr(A)] + r)
    return rows, N0, h, D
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
cases = 0
for w in ((1, 1, 1, 1), (2, 1, 1, 1), (1, 2, 1, 2), (3, 2, 2, 1), (1, 0, 2, 1), (2, 2, 2, 2)):
    for B in range(1, sum(w) + 1):
        for n in (1, 2, 3):
            for aux in ((), (([-75, 2], 2),), (([1740, -84, 1], 2),)):
                rows, N0, h, D = four_rows(w, B, n, aux)
                assert det(rows) != 0, (w, B, n)
                T = max(h, D + 3 - h); L = lcm(*range(1, T + 1))
                Vp = {p: min(vp(Fr(c), p) + r*i for i, c in enumerate(N0) if c) for p, r in ((2, 4), (3, 2), (5, 1))}
                Ecl = 1
                for p, r in ((2, 4), (3, 2), (5, 1)): Ecl *= p**max(0, r*h - Vp[p])
                assert all((Ecl*L*v).denominator == 1 for row in rows for v in row), (w, B, n)
                cases += 1
print('four-endpoint profiles: rank 4 and clearing by E*lcm(1..max(h, D+3-h)) hold in all %d small cases (with and without an even auxiliary factor)  [%.0f s]' % (cases, time.time() - t0))
# ---- 4. Kummer saturation: p in Phi  =>  p | binom(h+E, h-j) for all j <= J
rng = random.Random(4); hits = 0; trials = 0
def vpi(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
for _ in range(200000):
    k = rng.randint(2, 6); d = [rng.randint(1, 4) for _ in range(k)]; t = [rng.randint(0, 400) for _ in range(k)]
    v = [rng.randint(0, di) for di in d]; J = rng.randint(0, 3)
    tot = sum(vi*ti for vi, ti in zip(v, t))
    if tot <= J + 1: continue
    h = rng.randint(J + 1, tot); Ex = tot - h
    p = rng.choice([7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61])
    trials += 1
    if sum(di*(ti % p) for di, ti in zip(d, t)) + J < h % p:
        hits += 1
        assert all(comb(h + Ex, h - j) % p == 0 for j in range(J + 1)), (d, t, v, h, p)
print('Kummer saturation: %d random configurations, %d satisfy the support test, and in every one p divides binom(h+E, h-j) for all j <= J' % (trials, hits))
N = 100899999999840; p = 1009
print('witness: N mod 1009 = %d (claimed 849); v_1009 of lcm(1..N) = %d (claimed 4); the request\'s 1008999999999840 mod 1009 = %d' % (N % p, int(log(N)/log(p)), 1008999999999840 % p))
