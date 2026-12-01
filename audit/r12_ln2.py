# Round 12, effective ln 2 (Marcovecchio parameters): my own checks.  Nothing imported from the archive.
from fractions import Fraction as Fr
from math import floor, lcm, isqrt, comb, factorial
from itertools import permutations
import mpmath as mp, time
from flint import fmpq_poly, fmpq, fmpz
t0 = time.time()
AB = [(3, 0), (4, 1), (5, 2)]
# (a) Omega: max over the six re-pairings of sum floor((a+b_sigma)x) - sum floor((a+b)x)
def phi(x): return max(sum(floor((a + bs)*x) for (a, _), bs in zip(AB, perm)) for perm in permutations([0, 1, 2])) - sum(floor((a + b)*x) for a, b in AB)
Om = [(Fr(1, 6), Fr(3, 7)), (Fr(1, 2), Fr(5, 7)), (Fr(3, 4), Fr(6, 7))]
inOm = lambda x: any(l <= x < r for l, r in Om)
bp = sorted({Fr(i, h) for h in range(3, 8) for i in range(h + 1)})
okO = all(phi(l) == int(inOm(l)) and phi((l + r)/2) == int(inOm((l + r)/2)) for l, r in zip(bp, bp[1:]))
vals = {phi(Fr(k, 9240)) for k in range(9240)}
print('Omega identity (gain 1 exactly on [1/6,3/7) u [1/2,5/7) u [3/4,6/7), 0 elsewhere): %s ; values taken: %s' % (okO, sorted(vals)))
# (b) exact rows
def isprime(p): return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))
def rows(n):
    s = fmpq_poly([0, 1]); c = fmpq_poly([1])
    for a, b in AB:
        h = (a + b)*n; f = fmpq_poly([1])
        for k in range(h): f *= (s + (b*n - k))
        c *= f/fmpq(factorial(h))
    out = []
    deg = 15*n + 2
    for j in range(3):
        f = (s**j)*c; fp = f.derivative()
        def summ(g):
            v = [g(fmpq(r)) for r in range(deg + 2)]; tot = fmpq(0)
            while v:
                tot += v[0]; v = [v[i + 1] - v[i] for i in range(len(v) - 1)]
            return 2*tot
        out.append((summ(f), summ(fp)))
    return out, c
mp.mp.dps = 400
LN2 = mp.log(2)
worstI = worstA = -1e9; allok = True; lead = {}
for n in range(1, 11):
    R_, c = rows(n)
    L = lcm(*range(1, 7*n + 1))
    Dn = 1
    for p in range(2, 7*n + 1):
        if isprime(p) and p*p > 7*n and inOm(Fr(n, p) - n//p): Dn *= p
    Cn = fmpq(L, 2**n*Dn)
    ok = all((Cn*A).q == 1 and (Cn*B).q == 1 for A, B in R_)
    extra2 = all((Cn*A/2).q == 1 and (Cn*B/2).q == 1 for A, B in R_)
    # every prime with p^2 > 7n: is the deletion exactly what the true values allow?
    minors = [R_[i][0]*R_[k][1] - R_[k][0]*R_[i][1] for i in range(3) for k in range(i + 1, 3)]
    rank2 = any(m != 0 for m in minors)
    allok &= ok and rank2
    lead[n] = (Dn, int((Cn*R_[0][0]).p), int((Cn*R_[0][1]).p))
    for j, (A, B) in enumerate(R_):
        Am = mp.mpf(int(A.p))/int(A.q); Bm = mp.mpf(int(B.p))/int(B.q)
        I = Am*LN2 - Bm
        worstI = max(worstI, float(mp.log(abs(I)) - (32*LN2 + 21*mp.log(1 + 8*n) - mp.mpf('9.6168819473')*n)))
        worstA = max(worstA, float(mp.log(abs(Am)) - (22*LN2 + 3*mp.log(1 + n) + mp.mpf('20.070258138')*n)))
    if n in (1, 3, 5): print('   n=%d: deletion product %d, cleared leading pair %d %d ; all six cleared: %s ; spare factor 2: %s ; rank 2: %s' % (n, Dn, lead[n][1], lead[n][2], ok, extra2, rank2))
print('exact rows n = 1..10: integrality with C_n = lcm(1..7n)/(2^n D_n) and rank 2 at every n: %s ; max log slack of |I_j| bound %.1f, of |A_j| bound %.1f (both must be < 0)  [%.0f s]' % (allok, worstI, worstA, time.time() - t0))
# (c) Mellin integral at n = 1, 2 against the exact rows
mp.mp.dps = 60
for n in (1, 2):
    R_, c = rows(n); cc = [mp.mpf(int(x.p))/int(x.q) for x in c.coeffs()]
    Rr = mp.mpf('1.866165164702872'); Z = mp.floor(n*Rr) + mp.mpf(1)/2
    for j in range(3):
        def g(u):
            s_ = mp.mpc(Z, u)
            return s_**j*mp.polyval(cc[::-1], s_)*mp.power(2, -s_)*(mp.pi/mp.sin(mp.pi*s_))**2
        val = mp.quad(g, [-mp.inf, -8, -2, 0, 2, 8, mp.inf])/(2*mp.pi)        # (1/2 pi i) * i du
        A, B = R_[j]; ex = mp.mpf(int(A.p))/int(A.q)*mp.log(2) - mp.mpf(int(B.p))/int(B.q)
        assert abs(val - ex) < mp.mpf(10)**-30*abs(ex), (n, j, val, ex)
print('Mellin integral on Re s = floor(nR)+1/2 reproduces A_j ln 2 - B_j to 30 digits at n = 1, 2 (6 integrals)')
# (d) constants
mp.mp.dps = 40
Rr = mp.mpf('1.866165164702872')
prim = lambda v, y: v*mp.log(abs(mp.mpc(v, y))) - v + y*mp.atan(v/y)
def Phi(y, R=Rr): return -R*mp.log(2) - 2*mp.pi*y + sum(prim(R + b, y) - prim(R - a, y) - (a + b)*(mp.log(a + b) - 1) for a, b in AB)
ystar = mp.findroot(lambda y: mp.diff(Phi, y), mp.mpf('1.29'))
pm = Phi(ystar)
# is the contour abscissa a saddle (stationary in R as well)?
dR = mp.diff(lambda R: Phi(ystar, R), Rr)
print('profile: stationary y* = %s, max Phi = %s (claimed < -9.6168819473; y* = 1.294140012477937); dPhi/dR there = %s' % (mp.nstr(ystar, 16), mp.nstr(pm, 14), mp.nstr(dR, 3)))
grid = max(Phi(mp.mpf(k)/1000) for k in range(1, 40001)); print('   grid maximum of Phi over 0 < y <= 40: %s' % mp.nstr(grid, 14))
U = mp.mpf('23.2676696705943'); tab = [(mp.mpf(a + b)/(U - a)) for a, b in AB]
rate = sum(b*mp.log(1 + t) - (a + b)*mp.log(t) for (a, b), t in zip(AB, tab))
print('coefficient rate: sum[b log(1+t) - (a+b) log t] = %s (claimed < 20.070258138), prod(1+t) = %s (< 2)' % (mp.nstr(rate, 13), mp.nstr(mp.fprod(1 + t for t in tab), 12)))
# true growth rate of max_r c(r) 2^-r for comparison
best = max((sum((x + b)*mp.log(x + b) - (x - a)*mp.log(x - a) - (a + b)*mp.log(a + b) for a, b in AB) - x*mp.log(2), x) for x in [mp.mpf(k)/1000 for k in range(5001, 60000)])
print('   true exponential rate of the largest term: %s at r/n = %s' % (mp.nstr(best[0], 13), mp.nstr(best[1], 6)))
mass = sum(mp.digamma(mp.mpf(r.numerator)/r.denominator) - mp.digamma(mp.mpf(l.numerator)/l.denominator) for l, r in Om)
print('prime-deletion mass sum[psi(b) - psi(a)] = %s (certified lower bound 4.995102335109)' % mp.nstr(mass, 16))
Gc = 7*(1 + mp.mpf('2.453e-12')) - mp.mpf('4.995102335109') - mp.log(2)
E = mp.mpf('9.6168819473') - Gc - mp.mpf(10)**-10; F = mp.mpf('20.070258138') + Gc + mp.mpf(10)**-10
print('E = %s, F = %s, F/E = %s (claimed 8.305131462851, 21.382008622449, < 2.574553903); limit with exact constants: %s (Marcovecchio 2.574553902525824)'
      % (mp.nstr(E, 13), mp.nstr(F, 14), mp.nstr(F/E, 13), mp.nstr((best[0]*0 + mp.mpf('20.070258138') + 7 - mass - mp.log(2))/(-pm - 7 + mass + mp.log(2)), 16)))
n0 = mp.mpf(2)**190
print('intercept: log2 of 2 e^{F(n0+2)} = 2^%s (< 2^195); primes used exceed n0/2^36 = 2^154 > 2^150; 4e-12 >= 2.453e-12 + 2*150/2^75 = %s' % (mp.nstr(mp.log((F*(n0 + 2))/mp.log(2) + 1, 2), 8), mp.nstr(mp.mpf('2.453e-12') + 300/mp.mpf(2)**75, 6)))
# exact finite-T mass as in the proof: T = 2^36 blocks, J = 2^17 summed individually
eps = Fr(4, 10**12); T = 2**36; J = 2**17; grid_ = 10**22; tot = 0
for l, r in Om:
    for h in range(J): tot += floor(grid_*(Fr(1)/(h + l) - Fr(1)/(h + r)))
low = Fr(tot, grid_)
for l, r in Om:                                    # sum_{h=J}^{T-1} (r-l)/((h+l)(h+r)) >= (r-l) * integral_J^T dx/(x+r)^2
    low += (r - l)*(Fr(1)/(J + r) - Fr(1)/(T + r))
err = eps*(sum(1/l + 1/r for l, r in Om) + 6*(1 + Fr(36*69315, 100000)))
print('finite-T lower bound for log D/n: %.12f (claimed > 4.99510233510)' % float(low - err))
# (e) tail n >= 2^47
n1 = 2**47; lowf = 1 - Fr(1, 125000); upf = 1 + Fr(2, 10**8); S = Fr(0)
assert n1//1001 > 2**37
for h in range(1000):
    for l, r in Om: S += lowf/(h + l) - upf/(h + r)
ln2lo = Fr(int(mp.floor(mp.log(2)*10**25)), 10**25)
Gt = 7*(1 + Fr('2.87549e-7')) - S - ln2lo + Fr(1, 10**9)
Et = Fr('9.6168819473') - Gt - Fr(1, 10**9); Ft = Fr('20.070258138') + Gt + Fr(1, 10**9)
print('tail n >= 2^47: log D/n > %.8f (claimed 4.99427766); F/E = %.9f (claimed < 2.574909784); with n = ceil((t+1)/E), t >= 2e15: %.7f (claimed 2.5751)' % (float(S), float(Ft/Et), float(Ft/Et + (1 + 1/Et)*Ft/(2*10**15))))
