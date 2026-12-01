# Round 13 component 2/3 (exact small-index arithmetic for the pi construction).  My own code.
#   R_j = 5 t^(2A+2j) (t^4+6t^2+25)^B / (25-t^2)^(C+1),   I_j = i * int_{conj(w)}^{w} R_j dt = A_j + pi*B_j,  w = -1+2i
from fractions import Fraction as Fr
from math import comb, lcm, isqrt
from functools import lru_cache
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
def gmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
W = (Fr(-1), Fr(2))
@lru_cache(maxsize=None)
def moments(A, B, C, j):
    """exact (A_j, B_j, c, P): c[r] = coefficient of (5-t)^(-r) (and of (5+t)^(-r)), r=1..C+1; P = polynomial part (in t)"""
    num = pmul([0]*(2*A + 2*j) + [5], ppow([25, 0, 6, 0, 1], B))            # in t
    den = ppow([25, 0, -1], C + 1)
    # polynomial part by long division (den has leading coefficient +-1)
    rem = num[:]; dq = len(num) - len(den); P = [0]*(dq + 1) if dq >= 0 else []
    for k in range(dq, -1, -1):
        c = rem[k + len(den) - 1]*den[-1]           # den[-1] = +-1
        P[k] = c
        if c:
            for i, d in enumerate(den): rem[k + i] -= c*d
    # Taylor coefficients at z = 5 - t of num(5-z)/(10-z)^(C+1), up to degree C
    sh = [0]*len(num)                                # num(5 - z) as a polynomial in z
    # Horner in t = 5 - z
    acc = [0]
    for coef in reversed(num):
        acc = pmul(acc, [5, -1]); acc[0] += coef
    sh = acc[:C + 1] + [0]*max(0, C + 1 - len(acc))
    ser = [Fr(comb(C + i, i), 10**(C + 1 + i)) for i in range(C + 1)]
    c = {}
    for r in range(1, C + 2):
        k = C + 1 - r
        c[r] = sum(sh[l]*ser[k - l] for l in range(k + 1))
    # rational part
    total = Fr(0)
    wp = W                                            # w^(k+1), start k = 0
    for k, coef in enumerate(P):
        if coef: total += Fr(coef, k + 1)*wp[1]
        wp = gmul(wp, W)
    inv1 = (Fr(6, 40), Fr(2, 40))                     # 1/(5-w) = 1/(6-2i)
    inv2 = (Fr(4, 20), Fr(-2, 20))                    # 1/(5+w) = 1/(4+2i)
    p1, p2 = inv1, inv2
    for r in range(2, C + 2):
        total += c[r]/(r - 1)*(p1[1] - p2[1])
        p1 = gmul(p1, inv1); p2 = gmul(p2, inv2)
    return -2*total, -c[1]/2, c, P
def vp(q, p):
    if q == 0: return 10**9
    v = 0; n, d = q.numerator, q.denominator
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v
def primes_upto(n): return [p for p in range(2, n + 1) if all(p % d for d in range(2, isqrt(p) + 1))]
def support_ok(A, B, C, p):
    """the archive's 'explicit deletion test' (one test for all three rows)"""
    lo = A % p; hi = lo + 2 + 2*(B % p) + p - 1 - (C % p)
    return not any((2*i + 1) % p == 0 for i in range(lo, hi + 1))
if __name__ == '__main__':
    import mpmath as mp, time
    t0 = time.time()
    # 0. quadrature sanity of my partial fractions
    mp.mp.dps = 60
    for (A, B, C) in ((1, 2, 3), (2, 3, 4), (0, 0, 0), (0, 1, 0), (3, 1, 5), (1, 2, 2)):
        for j in range(3):
            a_, b_, _, _ = moments(A, B, C, j)
            f = lambda t: 5*t**(2*A + 2*j)*(t**4 + 6*t**2 + 25)**B/(25 - t**2)**(C + 1)
            q = 1j*mp.quad(f, [mp.mpc(-1, -2), mp.mpc(-1, 0), mp.mpc(-1, 2)])
            ex = mp.mpf(a_.numerator)/a_.denominator + mp.pi*mp.mpf(b_.numerator)/b_.denominator
            assert abs(q - ex) < mp.mpf(10)**-45*max(1, abs(ex)), (A, B, C, j)
    print('partial fractions agree with 60-digit quadrature on 18 integrals; base values at (0,0,0): A_j = %s, B_j = %s' % ([str(moments(0, 0, 0, j)[0]) for j in range(3)], [str(moments(0, 0, 0, j)[1]) for j in range(3)]))
    # 1. rank 2 for every (A,B,C) in a box; clearing when H <= 4B
    box = [(A, B, C) for A in range(0, 9) for B in range(0, 9) for C in range(0, 13)]
    rk = cl = valchk = 0; worst_l = worst_5 = None
    for A, B, C in box:
        rows = [moments(A, B, C, j)[:2] for j in range(3)]
        # rank of the 3x2 matrix (A_j, B_j) is 2
        minors = [rows[i][0]*rows[k][1] - rows[k][0]*rows[i][1] for i in range(3) for k in range(i + 1, 3)]
        assert any(m != 0 for m in minors), ('rank fails', A, B, C); rk += 1
        H = 10*B - 5*C
        if H <= 4*B:
            D = max(1, C, 2*(A + 2*B - C) + 4); s5 = max(0, 2*(C - A - B))
            Cc = Fr(5**s5)*Fr(2)**(4 - H//2)*lcm(*range(1, D + 1))
            for j in range(3):
                assert (Cc*rows[j][0]).denominator == 1 and (Cc*rows[j][1]).denominator == 1, ('clearing fails', A, B, C, j)
                c = moments(A, B, C, j)[2]
                for r in range(1, C + 2):                 # their index is r-1
                    if c[r] != 0:
                        l_ = 2*vp(c[r], 2) - (H + 3*(r - 1) - 2); f_ = vp(c[r], 5) - (2*(A + j + B - C) + (r - 1))
                        assert l_ >= 0 and f_ >= 0, ('valuation claim fails', A, B, C, j, r, l_, f_)
                        worst_l = l_ if worst_l is None else min(worst_l, l_); worst_5 = f_ if worst_5 is None else min(worst_5, f_); valchk += 1
            cl += 1
    print('box 0<=A,B<=8, 0<=C<=12: rank 2 at all %d triples; clearing by 5^s5 2^(4-floor(H/2)) lcm(1..D) holds at all %d triples with H<=4B (x3 moments);'
          ' %d pole coefficients satisfy both valuation claims (tightest slack: lambda %d, 5-adic %d)  [%.0f s]' % (rk, cl, valchk, worst_l, worst_5, time.time() - t0))
    # is the hypothesis H <= 4B needed?
    viol = 0; tot = 0
    for A, B, C in box:
        H = 10*B - 5*C
        if H > 4*B:
            D = max(1, C, 2*(A + 2*B - C) + 4); s5 = max(0, 2*(C - A - B)); Cc = Fr(5**s5)*Fr(2)**(4 - H//2)*lcm(*range(1, D + 1)); tot += 1
            if any((Cc*v).denominator != 1 for j in range(3) for v in moments(A, B, C, j)[:2]): viol += 1
    print('   outside the hypothesis (H > 4B): the same factor fails at %d of %d triples (so the hypothesis matters; all schedules used satisfy it)' % (viol, tot))
    # 2. schedules: deletion test => truly deletable; top band never deletable; Cartier formula
    def sched(kind, n):
        if kind == 'ZZ': return (n, 2*n, 3*n)
        if kind == 'ceil': return (n, 2*n, -(-5570*n//1857))
        return (1857*n//5570, 3714*n//5570, n)
    stats = {}
    for kind, rng in (('ZZ', range(1, 15)), ('ceil', range(1, 15)), ('floor', range(1, 41))):
        dele = miss = top = topbad = tests = 0; missed = []
        for n in rng:
            A, B, C = sched(kind, n); H = 10*B - 5*C; assert H <= 4*B
            D = max(1, C, 2*(A + 2*B - C) + 4); s5 = max(0, 2*(C - A - B)); L0 = lcm(*range(1, D + 1))
            base = Fr(5**s5)*Fr(2)**(4 - H//2)*L0
            vals = [moments(A, B, C, j)[:2] for j in range(3)]
            assert all((base*v).denominator == 1 for row in vals for v in row)
            Phi = 1
            for p in primes_upto(D):
                if p in (2, 5) or p*p <= D: continue
                tests += 1
                truly = all(vp(row[0], p) >= 0 for row in vals)          # rational parts p-integral <=> p removable from lcm
                if support_ok(A, B, C, p):
                    assert truly and all(vp(row[1]*2, p) >= 1 or row[1] == 0 for row in vals), ('support test admits a non-removable prime', kind, n, p)
                    dele += 1; Phi *= p
                elif truly: miss += 1; missed.append((n, p))
                if p >= 7 and C < p <= D <= 2*p and 2*A <= p - 1 and B <= C:
                    top += 1; topbad += truly
            assert all((base/Phi*v).denominator == 1 for row in vals for v in row)
        print('   %-5s schedule, n=%d..%d: %d (n,p) tests with p^2>D; %d pass the support test and are all truly removable; %d removable but missed by the support test %s; top band: %d primes, removable %d'
              % (kind, rng[0], rng[-1], tests, dele, miss, missed[:6], top, topbad))
    # top band over the whole box
    tb = tbbad = 0
    for A, B, C in box:
        D = 2*(A + 2*B - C) + 4
        for p in primes_upto(max(D, 2)):
            if p >= 7 and C < p <= D <= 2*p and 2*A <= p - 1 and B <= C:
                tb += 1; tbbad += all(vp(moments(A, B, C, j)[0], p) >= 0 for j in range(3))
    print('   top-band lemma on the box: %d (A,B,C,p) with C<p<=D<=2p, 2A<=p-1, B<=C; cases where all three A_j are p-integral: %d' % (tb, tbbad))
    for n, p in ((14, 7), (22, 11), (23, 11)):
        A, B, C = sched('floor', n)
        print('   floor n=%d p=%d (A,B,C)=%s: support test passes: %s ; all A_j,B_j p-integral: %s' % (n, p, (A, B, C), support_ok(A, B, C, p), all(vp(v, p) >= 0 for j in range(3) for v in moments(A, B, C, j)[:2])))
    # Cartier formula:  p*A_j(A,B,C) = eps_p * sum_{s=0..3} h[(p-1)/2 + s p - (A mod p) - j] * A_0(A1+s, B1, C1)  (mod p)
    def cartier_rhs(A, B, C, j, p):
        a1, ar = divmod(A, p); b1, br = divmod(B, p); c1, cr = divmod(C, p)
        h = pmul(ppow([25, 6, 1], br), ppow([25, -1], p - 1 - cr))
        tot = 0
        for s in range(4):
            idx = (p - 1)//2 + p*s - ar - j
            if 0 <= idx < len(h):
                v = moments(a1 + s, b1, c1, 0)[0]
                tot += h[idx]*v.numerator*pow(v.denominator, -1, p)
        return (1 if p % 4 == 1 else -1)*tot % p
    cmp_ = 0
    trip = [(n//3, 2*n//3, n) for n in range(1, 31)] + [(n, 2*n, 3*n) for n in range(1, 13)] + [sched('ceil', n) for n in range(1, 13)] + [(A, B, C) for A in range(0, 5) for B in range(0, 5) for C in range(0, 7)]
    for A, B, C in trip:
        D = max(1, C, 2*(A + 2*B - C) + 4)
        for p in primes_upto(D):
            if p <= 5 or p*p <= D: continue
            for j in range(3):
                v = p*moments(A, B, C, j)[0]
                assert vp(v, p) >= 0
                assert v.numerator*pow(v.denominator, -1, p) % p == cartier_rhs(A, B, C, j, p), ('Cartier formula fails', A, B, C, j, p)
                cmp_ += 1
    print('   Cartier endpoint formula mod p holds in all %d (triple, prime, moment) comparisons (schedules and a general box)  [%.0f s]' % (cmp_, time.time() - t0))
