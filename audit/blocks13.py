# Round 13 component 3: literal Bai blocks (A,B,C) = (1857N, 3714N, 5570N).  My own code.
#  Part 1: block 1 by exact rational partial fractions (FLINT integers), all eligible primes tested on the true denominators.
#  Part 2: every block, every eligible prime: direct computation of p*a_j mod p (no Cartier formula, no pi), against the support test.
import sys, time
from math import isqrt, comb
from flint import fmpz_poly, nmod_poly, fmpq, fmpz
t0 = time.time()
def primes_upto(n):
    s = bytearray([1])*(n + 1); s[0:2] = b'\0\0'
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
def support_ok(A, B, C, p):
    lo = A % p; hi = lo + 2 + 2*(B % p) + p - 1 - (C % p)
    return not any((2*i + 1) % p == 0 for i in range(lo, hi + 1))
def exact_block(N):
    A, B, C = 1857*N, 3714*N, 5570*N
    out = []
    y = fmpz_poly([0, 1]); Qy = fmpz_poly([25, 6, 1]); den = fmpz_poly([25, -1])**(C + 1)
    z5 = fmpz_poly([5, -1]); Qz = z5**4 + 6*z5**2 + 25
    binser = fmpz_poly([comb(C + i, i)*10**(C - i) for i in range(C + 1)])          # 10^(2C+1) (10-z)^-(C+1) mod z^(C+1)
    QB = Qz.pow_trunc(B, C + 1); QyB = Qy**B
    for j in range(3):
        num = 5*y**(A + j)*QyB
        P, rem = divmod(num, den)
        ser = (5*z5.pow_trunc(2*A + 2*j, C + 1)).mul_low(QB, C + 1).mul_low(binser, C + 1)
        cs = ser.coeffs(); cs += [fmpz(0)]*(C + 1 - len(cs))
        scale = fmpz(10)**(2*C + 1)
        tot = fmpq(0)
        wr, wi = -1, 2                                       # w^(2m+1)
        for m, coef in enumerate(P.coeffs()):
            if coef != 0: tot += fmpq(coef*wi, 2*m + 1)
            wr, wi = wr*(-3) - wi*(-4), wr*(-4) + wi*(-3)    # times w^2 = -3-4i
        g1 = (6, 2); g2 = (4, -2); x1 = g1; x2 = g2          # (6+2i)^m/40^m = (5-w)^-m ; (4-2i)^m/20^m = (5+w)^-m
        acc = fmpq(0)
        for r in range(2, C + 2):
            mexp = r - 1
            cr = cs[C + 1 - r]
            if cr != 0:
                acc += fmpq(cr*(x1[1] - x2[1]*2**mexp), fmpz(40)**mexp*mexp)
            x1 = (x1[0]*6 - x1[1]*2, x1[0]*2 + x1[1]*6); x2 = (x2[0]*4 + x2[1]*2, -x2[0]*2 + x2[1]*4)
        a_j = -2*(tot + acc/scale); b_j = fmpq(-cs[C], 2*scale)
        out.append((a_j, b_j))
    return out
def modular_all(N, p):
    """[p*a_j mod p for j = 0,1,2] for the literal block N, by direct arithmetic mod p (p^2 > D, p not dividing 10)"""
    A, B, C = 1857*N, 3714*N, 5570*N
    Y = nmod_poly([0, 1], p)
    base = 5*Y**A*nmod_poly([25, 6, 1], p)**B
    denp = nmod_poly([25, p - 1], p)**(C + 1)
    w2 = ((-3) % p, (-4) % p)
    def gpow(b_, e):
        r = (1, 0)
        while e:
            if e & 1: r = ((r[0]*b_[0] - r[1]*b_[1]) % p, (r[0]*b_[1] + r[1]*b_[0]) % p)
            b_ = ((b_[0]*b_[0] - b_[1]*b_[1]) % p, (2*b_[0]*b_[1]) % p); e >>= 1
        return r
    z5 = nmod_poly([5, p - 1], p); Qz = z5**4 + 6*z5**2 + 25
    S0 = (5*z5.pow_trunc(2*A, C + 1)).mul_low(Qz.pow_trunc(B, C + 1), C + 1)
    S0 = S0.mul_low(nmod_poly([10, p - 1], p).pow_trunc(C + 1, C + 1).inverse_series_trunc(C + 1), C + 1)
    i40 = pow(40, -1, p); i20 = pow(20, -1, p)
    g1 = (6*i40 % p, 2*i40 % p); g2 = (4*i20 % p, (-2*i20) % p)
    pol = [(mexp, (gpow(g1, mexp)[1] - gpow(g2, mexp)[1])*pow(mexp//p, -1, p) % p) for mexp in range(p, C + 1, p)]
    out = []
    for j in range(3):
        P, rem = divmod(base*Y**j, denp)
        tot = 0
        for m in range((p - 1)//2, P.degree() + 1, p):       # 2m+1 = p*(odd)
            pm = int(P[m])
            if pm:
                wp = gpow(w2, m); im = (wp[0]*2 - wp[1]) % p
                tot += pm*im*pow((2*m + 1)//p, -1, p)
        ser = S0 if j == 0 else S0.mul_low(z5**(2*j), C + 1)
        for mexp, fac in pol:
            cr = int(ser[C - mexp])
            if cr: tot += cr*fac
        out.append((-2*tot) % p)
    return out
def modular(N, p, j): return modular_all(N, p)[j]
if __name__ == '__main__':
    blocks = [int(x) for x in sys.argv[1:]] or [1, 2, 3, 4, 5, 6, 7, 8]
    ex = exact_block(1)
    A, B, C = 1857, 3714, 5570; D = max(C, 2*(A + 2*B - C) + 4)
    H = 10*B - 5*C
    print('block 1 exact: D = %d, floor(H/2) = %d; bits of numerator/denominator: a_j %s ; b_j %s  [%.0f s]'
          % (D, H//2, [(int(a.p).bit_length(), int(a.q).bit_length()) for a, b in ex], [(int(b.p).bit_length(), int(b.q).bit_length()) for a, b in ex], time.time() - t0), flush=True)
    # clearing claim K = 25 * 2^(4 - floor(H/2)) * lcm(1..D)
    from math import lcm
    L = fmpz(lcm(*range(1, D + 1)))
    K = fmpq(25*L, fmpz(2)**(H//2 - 4))
    assert all((K*a).q == 1 and (K*b).q == 1 for a, b in ex)
    print('   K = 25*2^(4-floor(H/2))*lcm(1..D) clears all six numbers of block 1')
    ps = [p for p in primes_upto(D) if p > 5 and p*p > D]
    truly = [p for p in ps if all(int(a.q) % p for a, b in ex) and all(int(b.q) % p for a, b in ex)]
    sup = [p for p in ps if support_ok(A, B, C, p)]
    mod = [p for p in ps if not any(modular_all(1, p))]
    print('   block 1: %d eligible primes; removable by the true denominators: %d; support test: %d; my modular computation: %d; all three lists identical: %s  [%.0f s]'
          % (len(ps), len(truly), len(sup), len(mod), truly == sup == mod, time.time() - t0), flush=True)
    # after removing them the cleared rows are still integral
    Phi = 1
    for p in truly: Phi *= p
    assert all((K/Phi*a).q == 1 and (K/Phi*b).q == 1 for a, b in ex)
    tot_tests = tot_del = 0
    claimed = {1: (919, 150), 2: (1710, 290), 3: (2463, 409), 4: (3184, 525), 5: (3893, 644), 6: (4587, 755), 7: (5271, 866), 8: (5957, 987)}
    for N in blocks:
        A, B, C = 1857*N, 3714*N, 5570*N; D = max(C, 2*(A + 2*B - C) + 4)
        ps = [p for p in primes_upto(D) if p > 5 and p*p > D]
        dele = miss = wrong = 0
        for p in ps:
            s_ = support_ok(A, B, C, p)
            m_ = not any(modular_all(N, p))
            dele += m_; miss += (m_ and not s_); wrong += (s_ and not m_)
        tot_tests += len(ps); tot_del += dele
        print('   block %d: prime tests %d, joint deletions %d (claimed %s), removable but missed by the support test %d, support test wrong %d  [%.0f s]'
              % (N, len(ps), dele, claimed[N], miss, wrong, time.time() - t0), flush=True)
    print('   total %d prime-block pairs, %d joint deletions (claimed 27,984 and 4,626)' % (tot_tests, tot_del))
