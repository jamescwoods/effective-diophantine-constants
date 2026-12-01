# Round 13, component 1: prime-deleted three-moment forms in 1, ln 2, ln 3.  My own code; nothing imported from the archive.
from fractions import Fraction as Fr
from math import comb, lcm, gcd, floor, ceil, isqrt
import mpmath as mp, sys, time
t0 = time.time()
def frac(x): return x - floor(x)
def E(s, B):
    a = (B - 1)//2; b = B - a
    return frac(a*s/B - Fr(1, 2)) + 2*frac(b*s/B) - frac(s)
def chambers(B):
    a = (B - 1)//2; b = B - a
    pts = sorted(set([Fr(j) for j in range(B + 1)] + [Fr(B*k, b) for k in range(b + 1)] + [Fr(B*(2*k + 1), 2*a) for k in range(a + 1) if Fr(B*(2*k + 1), 2*a) <= B]))
    out = []
    for lo, hi in zip(pts, pts[1:]):
        e0 = E(lo, B)                                   # right-continuous value at the left end; slope b/B on the piece
        m = (lo + hi)/2
        assert E(m, B) == e0 + (m - lo)*Fr(b, B), (B, lo, hi)
        if e0 < 0:
            z = lo - e0*Fr(B, b); out.append((lo, min(hi, z)))
    return out
def isprime(p): return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))
def pmul(x, y):
    r = [0]*(len(x) + len(y) - 1)
    for i, u in enumerate(x):
        if u:
            for j, v in enumerate(y): r[i + j] += u*v
    return r
def ppow(p, e):
    r = [1]; base = p
    while e:
        if e & 1: r = pmul(r, base)
        e >>= 1
        if e: base = pmul(base, base)
    return r
def moments(B, n, j):
    """Exact A_j (coefficient of 1/x and 1/(70-x)), r_j1 (rational part on [35,40]), r_j2 (on [40,42]) by partial fractions in x."""
    a = (B - 1)//2; b = B - a; N = B*n
    num = pmul(ppow([-35, 1], 2*(a*n + j)), pmul(ppow(pmul([-30, 1], [-40, 1]), b*n), ppow(pmul([-28, 1], [-42, 1]), b*n)))
    # Laurent coefficients at x = 0 of num / (x (70 - x))^(N+1)
    ser = [Fr(comb(N + i, i), 70**(N + 1 + i)) for i in range(N + 1)]
    ah = {h: sum(num[l]*ser[N + 1 - h - l] for l in range(N + 2 - h)) for h in range(1, N + 2)}
    den = ppow([0, 70, -1], N + 1)
    rem = num[:]; W = [0]*(len(num) - len(den) + 1)
    while len(rem) >= len(den):                              # leading coefficient of den is +-1: exact integer division
        co = rem[-1]*den[-1]; W[len(rem) - len(den)] = co
        for i in range(len(den)): rem[len(rem) - len(den) + i] -= co*den[i]
        rem.pop()
    assert len(W) - 1 == (B + 1)*n + 2*j - 2
    def prim(x):
        v = sum(Fr(c)*Fr(x)**(i + 1)/(i + 1) for i, c in enumerate(W))
        for h, c in ah.items():
            if h >= 2: v += c/(h - 1)*(-Fr(1, x**(h - 1)) + Fr(1, (70 - x)**(h - 1)))
        return v
    # spot identity: value of the decomposition at x = 1 and x = 3 equals f(1), f(3)
    for x0 in (1, 3):
        lhs = Fr(sum(c*x0**i for i, c in enumerate(num)), (x0*(70 - x0))**(N + 1))
        rhs = sum(c*x0**i for i, c in enumerate(W)) + sum(c*(Fr(1, x0**h) + Fr(1, (70 - x0)**h)) for h, c in ah.items())
        assert lhs == rhs
    return ah[1], prim(40) - prim(35), prim(42) - prim(40), ah
def gap_ok(B, n, j, p):
    a = (B - 1)//2; b = B - a
    r0 = (a*n + j) % p; r1 = (b*n) % p; r = (B*n) % p
    lo, hi = r0, r0 + 2*r1 + p - 1 - r
    return not any(k % p == (p - 1)//2 for k in range(lo, hi + 1))
def admitted(B, n, p, ch):
    a = (B - 1)//2; b = B - a
    s = Fr(B*n, p) % B
    if not any(l <= s < h for l, h in ch): return False
    return all((2*a*n + 2*j + 1) % p for j in range(3)) and all((2*b*n + d) % p for d in range(7))
def vp(q, p):
    if q == 0: return 10**9
    v = 0; nu, de = q.numerator, q.denominator
    while nu % p == 0: nu //= p; v += 1
    while de % p == 0: de //= p; v -= 1
    return v
mp.mp.dps = 60
for B in (23, 25, 27):
    a = (B - 1)//2; b = B - a
    ch = chambers(B)
    print('B=%d: %d chambers per period; total length %.6f; first chamber starts at %s' % (B, len(ch), float(sum(h - l for l, h in ch)), ch[0][0]))
    # criterion => support-gap test for all three moments, for every n <= 400 and every prime in range
    tested = 0; psq = 0
    for n in range(1, 401):
        for p in range(11, (B + 1)*n + 1):
            if not isprime(p): continue
            if admitted(B, n, p, ch):
                assert all(gap_ok(B, n, j, p) for j in range(3)), (B, n, p)
                tested += 1; psq += (p*p <= (B + 1)*n + 3)
    print('   criterion E(N/p)<0 (+10 exclusions) implies the support-gap test at j=0,1,2: %d (n,p) pairs, n<=400, no failure; of these %d have p^2 inside the lcm range' % (tested, psq))
    exact = 0; dels = 0; extra = 0; sq_cases = []
    for n in range(1, 9):
        N = B*n; L = lcm(*range(1, (B + 1)*n + 4)); C0 = 70*2**((4*B - 7*b)*n)*L
        rows = []
        for j in range(3):
            A, r1, r2, ah = moments(B, n, j)
            assert all((C0*v).denominator == 1 for v in (A, r1, r2)), 'clearing fails'
            # stronger statement of the text: 70*2^((4B-7b)n) * a_h divisible by 840^(h-1)
            K0 = 70*2**((4*B - 7*b)*n)
            assert all((K0*c/840**(h - 1)).denominator == 1 for h, c in ah.items())
            rows.append((A, r1, r2)); exact += 1
        det = sum(rows[0][i]*(rows[1][(i + 1) % 3]*rows[2][(i + 2) % 3] - rows[2][(i + 1) % 3]*rows[1][(i + 2) % 3]) for i in range(3))
        assert det != 0
        Phi = 1
        for p in range(11, (B + 1)*n + 4):
            if not isprime(p): continue
            adm = admitted(B, n, p, ch) and p <= (B + 1)*n
            truly = all(vp(C0*v, p) >= 1 for row in rows for v in row)            # can one factor p be dropped from C0?
            if adm:
                assert truly, ('criterion admits a prime that cannot be deleted', B, n, p)
                Phi *= p; dels += 1
                if p*p <= (B + 1)*n + 3: sq_cases.append((n, p))
            elif truly: extra += 1
        assert all(((C0//Phi)*v).denominator == 1 for row in rows for v in row)
        if n <= 4:
            # independent quadrature of the six integrals
            mp.mp.dps = int(12*N*0.31) + 140
            for j, (A, r1, r2) in enumerate(rows):
                f = lambda x: ((x - 35)**2)**(a*n + j)*((x - 35)**2 - 25)**(b*n)*((x - 35)**2 - 49)**(b*n)/(x*(70 - x))**(N + 1)
                for (lo, hi), L_, r in (((35, 40), mp.log(mp.mpf(4)/3), r1), ((40, 42), mp.log(mp.mpf(9)/8), r2)):
                    ex = mp.mpf(A.numerator)/A.denominator*L_ + mp.mpf(r.numerator)/r.denominator
                    with mp.workdps(170):
                        q = mp.quad(f, mp.linspace(lo, hi, 5 if n <= 2 else 41))
                    assert abs(q/ex - 1) < mp.mpf(10)**(-100 if n <= 2 else -35), (B, n, j, float(mp.log10(abs(q/ex - 1))))
            mp.mp.dps = 60
    print('   n=1..8: %d exact rows cleared by 70*2^((4B-7b)n)*lcm(1..(B+1)n+3); rank 3 at every n; %d admitted primes all truly deletable (C0/Phi clears all 9 values); %d further primes deletable in fact but not admitted; p^2-in-range deletions: %s; quadrature agrees to >100 digits at n=1,2 and >35 digits at n=3,4  [%.0f s]' % (exact, dels, extra, sq_cases, time.time() - t0))

    # deletions of primes whose square is inside the lcm range.
    # Mechanism (Cartier): for an admitted p the differential is exact mod p, so the Laurent coefficient a_h at the pole
    # vanishes mod p whenever p | h-1, and the polynomial-part coefficient W_i vanishes mod p whenever p | i+1.
    # Then every term a_h/(h-1), W_i/(i+1) loses at most v_p(L)-1 powers of p, so one factor p can be dropped from L.
    found = []
    for n in range(1, 81):
        for p in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
            if p*p <= (B + 1)*n + 3 and p <= (B + 1)*n and admitted(B, n, p, ch): found.append((n, p))
    def modcheck(n, p, j):
        N = B*n
        P = [1]
        def mul(P, Q):
            R = [0]*(len(P) + len(Q) - 1)
            for i1, c1 in enumerate(P):
                if c1:
                    for i2, c2 in enumerate(Q): R[i1 + i2] = (R[i1 + i2] + c1*c2) % p
            return R
        def pw(base, e):
            R = [1]
            while e:
                if e & 1: R = mul(R, base)
                base = mul(base, base); e >>= 1
            return R
        num = mul(mul(pw([(-35) % p, 1], 2*(a*n + j)), pw(mul([(-30) % p, 1], [(-40) % p, 1]), b*n)), pw(mul([(-28) % p, 1], [(-42) % p, 1]), b*n))
        inv70 = pow(70, -1, p)
        ser = [comb(N + i, i) % p * pow(inv70, N + 1 + i, p) % p for i in range(N + 1)]
        bad = 0; tested = 0
        for h in range(p + 1, N + 2, p):                      # h = 1 mod p, h >= 2
            ah = sum(num[l]*ser[N + 1 - h - l] for l in range(N + 2 - h)) % p
            tested += 1; bad += (ah != 0)
        # polynomial part: num = W*(70x - x^2)^(N+1) + (lower part); do the division mod p
        den = pw([0, 70 % p, p - 1], N + 1); Wd = len(num) - len(den)
        rem = num[:]; W = [0]*(Wd + 1); lead = pow(den[-1], -1, p)
        for k in range(Wd, -1, -1):
            c = rem[k + len(den) - 1]*lead % p; W[k] = c
            if c:
                for i2, d2 in enumerate(den): rem[k + i2] = (rem[k + i2] - c*d2) % p
        for i in range(p - 1, Wd + 1, p):
            tested += 1; bad += (W[i] != 0)
        return tested, bad
    tt = bb = 0
    for n, p in found:
        for j in range(3):
            t_, b_ = modcheck(n, p, j); tt += t_; bb += b_
    # control: the same test on primes that are NOT admitted must fail somewhere (otherwise the test is vacuous)
    ctrl = []
    for n in range(5, 81):
        for p in (11, 13, 17, 19, 23):
            if p*p <= (B + 1)*n + 3 and not admitted(B, n, p, ch) and all((2*a*n + 2*j + 1) % p for j in range(3)) and all((2*b*n + d) % p for d in range(7)):
                ctrl.append((n, p))
    cfail = sum(1 for n, p in ctrl[:40] if any(modcheck(n, p, j)[1] for j in range(3)))
    print('   p^2 | lcm cases with p admitted, n <= 80: %d pairs (first %s); Cartier coefficients tested %d, nonzero %d; control: %d of %d non-admitted (n,p) show a nonzero coefficient'
          % (len(found), found[:4], tt, bb, cfail, len(ctrl[:40])))
    assert bb == 0
    # direct exact confirmation for the cases with n <= 12
    for n, p in [q for q in found if q[0] <= 12][:3]:
        L = lcm(*range(1, (B + 1)*n + 4)); C0 = 70*2**((4*B - 7*b)*n)*L
        ok = all(vp(C0*v, p) >= 1 for j in range(3) for v in moments(B, n, j)[:3])
        print('      exact: B=%d n=%d p=%d, v_p(lcm)=%d: all nine cleared values still divisible by p: %s' % (B, n, p, vp(Fr(L), p), ok)); assert ok
