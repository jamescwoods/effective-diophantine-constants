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

PR = (2, 3, 5, 7, 13, 17)
def vp(x, p):
    x = abs(int(x)); e = 0
    while x % p == 0: x //= p; e += 1
    return e
ends_all = [1560] + xs
r = [max(vp(v, p) for a in ends_all for v in (a, Sv - a, Sv)) for p in PR]; u = [rp + vp(Sv, p) for rp, p in zip(r, PR)]
def vvec(f): return [min(vp(c, p) + i*up for i, c in enumerate(f) if c) for p, up in zip(PR, u)]
fee = [max(Fr(0), up - sum(w*vvec(f)[i] for w, f in zip(W8, base))) for i, up in enumerate(u)]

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
for n in range(1, 3):
    ex = [ceil(w*n) if i < 4 else 2*ceil(w*n/2) for i, w in enumerate(W8)]
    rows, Dz, Nx = integrate_rows(n, ex)
    Lc = lcm(*range(1, max(n, 2*(Dz - n) + 5) + 1))
    Z = Sv*prod(p**ceil(n*e) for p, e in zip(PR, fee))*Lc
    cleared = all((Z*v).q == 1 for row in rows for v in row)
    detM = fmpz_mat([[int((Z*v).p) for v in row] for row in rows]).det()
    extra = ''
    if n <= 2:
        dps = 1100; mp.mp.dps = dps + 40
        worst = 10**9
        pts = [mp.mpf(Sv)/2] + [mp.mpf(x) for x in xs]
        Nc = [mp.mpf(int(c.p))/int(c.q) for c in Nx.coeffs()]
        def integrand(x, j):
            z = x*(Sv - x); v = mp.mpf(2)
            for f, e in zip(base, ex): v *= mp.polyval(f[::-1], z)**e
            return v*(Sv*Sv - 4*z)**j/z**(n + 1)
        for d_ in range(3):
            for j in range(4):
                num_ = mp.quad(lambda x: integrand(x, j), mp.linspace(pts[d_], pts[d_ + 1], 6), method='gauss-legendre', maxdegree=7)
                ex_ = mp.mpf(int(rows[j][0].p))/int(rows[j][0].q)*mp.log(mp.mpf(RAT[d_].numerator)/RAT[d_].denominator) + mp.mpf(int(rows[j][d_ + 1].p))/int(rows[j][d_ + 1].q)
                rel = abs(num_/ex_ - 1)
                worst = min(worst, int(-mp.log10(rel)) if rel else dps)
        extra = '; quadrature agrees with A log + rational to %d digits (all 12 integrals)' % worst
        mp.mp.dps = 60
    print('n=%d: exponents %s...; deg_z N = %d (>= n: %s); multiplier S prod p^ceil(n f_p) lcm(1..%d) clears all 16 entries: %s; determinant nonzero (rank 4): %s; A_j nonzero: %s%s  [%.0f s]' %
          (n, ex[:6], Dz, Dz >= n, max(n, 2*(Dz - n) + 5), cleared, detM != 0, all(row[0] != 0 for row in rows), extra, time.time() - t0), flush=True)
