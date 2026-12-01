# Round 16 pure/: reflected S = 3315 form in 1, log 2, log 3, log 7 -- my own verification.
import sys, json, time, math
from fractions import Fraction as Fr
from math import comb, lcm, prod, ceil
import mpmath as mp
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, fmpz_mat, arb, ctx as flint_ctx
t0 = time.time(); ARCH = sys.argv[1]
data = json.load(open(ARCH + '/pure/candidate.json'))
Sv = 3315; scale = data['scale']; R = Fr(str(data['radius']))
base = [[int(c) for c in p] for p, w in data['items']]; W8 = [Fr(w, scale) for p, w in data['items']]
h = Fr(Sv, 2); xs = [1755, 1768, 1785]; E = [x*(Sv - x) for x in xs]; lo, hi = E[-1], h*h
assert base[0] == [Sv*Sv, -4] and base[1:4] == [[e, -1] for e in E]
degs = [len(f) - 1 for f in base]; tot = sum(w*d for w, d in zip(W8, degs))
print('profile: %d factors, degrees %s, sum of degrees %d, weighted degree %s = %.6f (needs 1 <= . <= 3/2); weights of the four endpoint factors %s' % (len(base), degs, sum(degs), tot, float(tot), [float(w) for w in W8[:4]]))
# exponent matrix
M = fmpz_mat([[-3, 2, 0], [6, -2, -1], [-4, -1, 2]]); det = M.det(); Minv = M.inv() if False else None
import sympy as sp
Ms = sp.Matrix([[-3, 2, 0], [6, -2, -1], [-4, -1, 2]]); assert abs(Ms.det()) == 1
print('logs: 9/8, 64/63, 49/48 (ratios of x/(S-x) at h, 1755, 1768, 1785: %s); exponent matrix determinant %s; sum of absolute entries of the inverse %s (claimed 59)' %
      ([str(Fr(b, Sv - b)/(Fr(a, 1)/(Sv - a))) for a, b in zip([h] + xs[:-1], xs)], Ms.det(), sum(abs(v) for v in Ms.inv())))
# ---------- Moebius uniform-sign test and real-root counts
zz = sp.symbols('z')
nonreal = []; signs = []
for i, f in enumerate(base):
    q = len(f) - 1
    H = fmpz_poly([0])
    for k, c in enumerate(f):
        H += fmpz_poly([c])*(fmpz_poly([0, -Sv*Sv])**k)*(fmpz_poly([1, -1])**(2*(q - k)))
    co = [int(c) for c in H.coeffs()]
    assert len(co) == 2*q + 1
    sg = 1 if all(c > 0 for c in co) else (-1 if all(c < 0 for c in co) else 0)
    signs.append(sg)
    pf = sp.Poly(f[::-1], zz); nreal = sp.polys.polytools.count_roots(pf); nin = sp.polys.polytools.count_roots(pf, lo, hi)
    if nreal < q: nonreal.append((i, q, nreal, nin))
print('uniform-sign test H_F(v) = (1-v)^(2d) F(-S^2 v/(1-v)^2): strictly one sign for %d of %d factors (signs: %d positive, %d negative, %d mixed); factors with nonreal roots (index, degree, real roots, roots in the physical interval): %s  [%.0f s]' %
      (sum(1 for s_ in signs if s_), len(base), signs.count(1), signs.count(-1), signs.count(0), nonreal, time.time() - t0), flush=True)
# pairwise coprime and squarefree
polys = [fmpz_poly(f) for f in base]; sq = fmpz_poly([1])
for p_ in polys: sq *= p_
g = sq.gcd(sq.derivative())
print('product of the factors: degree %d, squarefree: %s' % (sq.degree(), g.degree() == 0))
# ---------- secular polynomial and stationary points
sec = fmpz_poly([0])
for w, p_ in zip(W8, polys):
    others = fmpz_poly([1])
    for q_ in polys:
        if q_ is not p_: others *= q_
    sec += fmpz_poly([0, int(w*scale)])*p_.derivative()*others
sec -= fmpz_poly([scale])*sq
flint_ctx.prec = 600
roots = sec.complex_roots()
real_in = []
for r_, m_ in roots:
    if r_.imag.contains(0) and r_.real > lo and r_.real < float(hi):
        assert m_ == 1 and (r_.imag == 0 or r_.imag.rad() < 1e-100)
        real_in.append(r_.real)
mp.mp.dps = 60
def prof(z): return sum(mp.mpf(w.numerator)/w.denominator*mp.log(abs(mp.polyval(f[::-1], z))) for w, f in zip(W8, base)) - mp.log(abs(z))
vals = sorted((prof(mp.mpf(r_.mid().str(60, radius=False))), mp.mpf(r_.mid().str(60, radius=False))) for r_ in real_in)
Umax = vals[-1][0]
print('secular polynomial degree %d: real roots in the physical interval (%d, %s): %d (claimed 71); sup of the profile U = %s at z = %s (claimed U <= -1.310642810)  [%.0f s]' % (sec.degree(), lo, hi, len(real_in), mp.nstr(Umax, 12), mp.nstr(vals[-1][1], 12), time.time() - t0), flush=True)
# brute check of the supremum on a grid
grid = max(prof(mp.mpf(lo) + (mp.mpf(hi.numerator)/hi.denominator - lo)*mp.mpf(i)/20001) for i in range(1, 20001))
y = -R*(Sv + R); ym = mp.mpf(y.numerator)/y.denominator
G = prof(ym)
print('   grid check (20,000 points): max %s; coefficient rate G at y = -R(S+R), R = %s: %s (claimed 9.047203959)' % (mp.nstr(grid, 12), R, mp.nstr(G, 12)))
# ---------- contents and fees
PR = (2, 3, 5, 7, 13, 17)
def vp(x, p):
    x = abs(int(x)); e = 0
    while x % p == 0: x //= p; e += 1
    return e
ends_all = [1560] + xs
r = [max(vp(v, p) for a in ends_all for v in (a, Sv - a, Sv)) for p in PR]; u = [rp + vp(Sv, p) for rp, p in zip(r, PR)]
def vvec(f): return [min(vp(c, p) + i*up for i, c in enumerate(f) if c) for p, up in zip(PR, u)]
fee = [max(Fr(0), up - sum(w*vvec(f)[i] for w, f in zip(W8, base))) for i, up in enumerate(u)]
ar = sum(mp.mpf(z.numerator)/z.denominator*mp.log(p) for z, p in zip(fee, PR))
print('contents u_p = %s (claimed [3,4,2,1,2,2]); fees f_p = %s (claimed [0, 0, 51e-10, 0, 48e-10, 37e-10]); sum f_p log p = %s' % (u, [str(f_) for f_ in fee], mp.nstr(ar, 6)))
# ---------- constants I, J, W and the exponents
costs = [1]*4 + [2]*(len(base) - 4)
def supabs(f):
    cands = [mp.mpf(lo), mp.mpf(hi.numerator)/hi.denominator]
    if len(f) >= 3:
        d1 = [c*i for i, c in enumerate(f)][1:]
        for rt in mp.polyroots(d1[::-1], maxsteps=500, extraprec=2000):
            if abs(mp.im(rt)) < mp.mpf(10)**-30 and lo < mp.re(rt) < cands[1]: cands.append(mp.re(rt))
    return max(abs(mp.polyval(f[::-1], c)) for c in cands)
I_ = mp.log(2*(xs[-1] - mp.mpf(Sv)/2)/lo) + 3*mp.log(Sv*Sv - 4*lo) + sum(c*mp.log(max(1, supabs(f))) for f, c in zip(base, costs))
J_ = sum(c*mp.log(max(1, abs(mp.polyval(f[::-1], ym)))) for f, c in zip(base, costs)) + 3*mp.log((Sv + 2*mp.mpf(R.numerator)/R.denominator)**2) + mp.log(2)
Wc = 2*sum(c*d for c, d in zip(costs, degs)) + 6
print('constants: I = %s, J = %s, W = %d' % (mp.nstr(I_, 10), mp.nstr(J_, 10), Wc))
L2 = mp.log(2)
def rates(delta, offset, label):
    delta = mp.mpf(delta)
    cn = 1 + delta + ar
    cd = (1 + delta)*Wc + mp.log(Sv) + sum(mp.log(p) for p, e in zip(PR, fee) if e) + offset
    a = G + cn; b = -Umax - cn
    mu = a/b; K = (L2 + J_ + cd + a + mu*(I_ + cd + mp.log(2*59)))/L2
    nu = mu + (mp.ceil(K) + 2*mu)/2**24
    return mu, K, nu
for delta, off, claim in ((mp.mpf('4.6e-14'), mp.mpf(2)**4330, 'mu <= 32.343272197, K <= 2^4336'), (mp.mpf('1.93378e-8'), max(11, mp.mpf('.94')**2/(4*mp.mpf('1.93378e-8'))), 'mu <= 32.343274273, K = 549601367'),
                          (mp.mpf(1)/4000, 394, 'mu <= 32.370127906, K = 115686'), (mp.mpf(1)/10000, 1081, 'mu <= 32.354009292, K = 148687'), (mp.mpf(1)/16000, 2054, 'mu <= 32.349982071, K = 195483, nu <= 32.361637622')):
    mu, K, nu = rates(delta, off, claim)
    print('   delta = %s: mu = %s; K = %s; nu = mu + (K + 2 mu)/2^24 = %s   [claimed: %s]' % (mp.nstr(delta, 8), mp.nstr(mu, 12), ('2^%s' % mp.nstr(mp.log(K, 2), 9)) if K > 10**12 else mp.nstr(K, 12), mp.nstr(nu, 12) if K < 10**12 else '-', claim))
# ---------- exact rows n = 1..8 by partial fractions in x (my own method)
X = fmpq_poly([0, 1]); SX = fmpq_poly([Sv, -1]); ZX = X*SX
def compose(f):                                           # F(z(x)) as fmpq_poly in x
    out = fmpq_poly([0])
    for c in reversed(f): out = out*ZX + fmpq_poly([c])
    return out
FX = [compose(f) for f in base]; MOM = fmpq_poly([Sv*Sv]) - 4*ZX
def integrate_rows(n, ex):
    Nx = fmpq_poly([1])
    for Fx, e in zip(FX, ex): Nx *= Fx**e
    Dz = sum(d*e for d, e in zip(degs, ex))
    rows = []
    for j in range(4):
        P = Nx*MOM**j
        pc = [fmpq(c) for c in P.coeffs()]
        # Laurent coefficients at 0: a_h = [x^(n+1-h)] P(x) (S-x)^-(n+1)
        ser = [fmpq(comb(n + k, k), Sv**(n + 1 + k)) for k in range(n + 1)]
        a = {hh: sum(pc[n + 1 - hh - k]*ser[k] for k in range(n + 2 - hh) if n + 1 - hh - k < len(pc)) for hh in range(1, n + 2)}
        corr = fmpq_poly([0])
        for hh in range(1, n + 2):
            corr += a[hh]*(X**(n + 1 - hh)*SX**(n + 1) + SX**(n + 1 - hh)*X**(n + 1))
        num = P - corr; den = (X*SX)**(n + 1)
        quo, rem = divmod(num, den)
        assert rem == 0
        prim = quo.integral()
        def Fprim(x):                                     # rational part of the primitive at x
            x = fmpq(x.numerator, x.denominator) if isinstance(x, Fr) else fmpq(x)
            v = prim(x)
            for hh in range(2, n + 2): v += a[hh]*(-(1/x)**(hh - 1) + (1/(Sv - x))**(hh - 1))/(hh - 1)
            return v
        pts = [h] + xs
        vals_ = [Fprim(p_) for p_ in pts]
        rows.append([2*a[1]] + [2*(v1 - v0) for v0, v1 in zip(vals_, vals_[1:])])
    return rows, Dz, Nx
RAT = [Fr(9, 8), Fr(64, 63), Fr(49, 48)]
for n in range(1, 9):
    ex = [ceil(w*n) if i < 4 else 2*ceil(w*n/2) for i, w in enumerate(W8)]
    rows, Dz, Nx = integrate_rows(n, ex)
    Lc = lcm(*range(1, max(n, 2*(Dz - n) + 5) + 1))
    Z = Sv*prod(p**ceil(n*e) for p, e in zip(PR, fee))*Lc
    cleared = all((Z*v).q == 1 for row in rows for v in row)
    detM = fmpz_mat([[int((Z*v).p) for v in row] for row in rows]).det()
    extra = ''
    if n <= 2:
        dps = 600; mp.mp.dps = dps + 40
        worst = 10**9
        pts = [mp.mpf(Sv)/2] + [mp.mpf(x) for x in xs]
        Nc = [mp.mpf(int(c.p))/int(c.q) for c in Nx.coeffs()]
        def integrand(x, j):
            z = x*(Sv - x)
            return 2*mp.polyval(Nc[::-1], x)*(Sv*Sv - 4*z)**j/z**(n + 1)
        for d_ in range(3):
            for j in range(4):
                num_ = mp.quad(lambda x: integrand(x, j), mp.linspace(pts[d_], pts[d_ + 1], 6), maxdegree=11)
                ex_ = mp.mpf(int(rows[j][0].p))/int(rows[j][0].q)*mp.log(mp.mpf(RAT[d_].numerator)/RAT[d_].denominator) + mp.mpf(int(rows[j][d_ + 1].p))/int(rows[j][d_ + 1].q)
                rel = abs(num_/ex_ - 1)
                worst = min(worst, int(-mp.log10(rel)) if rel else dps)
        extra = '; quadrature agrees with A log + rational to %d digits (all 12 integrals)' % worst
        mp.mp.dps = 60
    print('n=%d: exponents %s...; deg_z N = %d (>= n: %s); multiplier S prod p^ceil(n f_p) lcm(1..%d) clears all 16 entries: %s; determinant nonzero (rank 4): %s; A_j nonzero: %s%s  [%.0f s]' %
          (n, ex[:6], Dz, Dz >= n, max(n, 2*(Dz - n) + 5), cleared, detM != 0, all(row[0] != 0 for row in rows), extra, time.time() - t0), flush=True)
