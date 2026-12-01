# Round 13 component 2: contour bounds (exact root counts with sympy, values with mpmath), prime-deletion cells,
# clearing constant, exponent and intercept of the effective Bai theorem.  My own code.
import sympy as sp, mpmath as mp, time
from fractions import Fraction as Fr
from math import floor
mp.mp.dps = 45
t0 = time.time()
u = sp.symbols('u', real=True)
def moduli(tx, ty):
    """|t^2|^2, |Q(t^2)|^2, |25-t^2|^2 as polynomials in u for t = tx + i ty (tx, ty polynomials in u, or in (c, sn))"""
    t = tx + sp.I*ty
    t2 = sp.expand(t*t); q = sp.expand(t2*t2 + 6*t2 + 25); d = sp.expand(25 - t2)
    sq = lambda z: sp.expand(sp.re(z)**2 + sp.im(z)**2)
    return sq(t2), sq(q), sq(d)
def analyse(name, prof, s, rho):
    A, B, C = prof
    sx, sy = sp.Rational(s[0]), sp.Rational(s[1]); rho = sp.Rational(rho)
    out = []
    F = lambda p1, p2, p3: (A*sp.log(p1) + B*sp.log(p2) - C*sp.log(p3))/(2*C)
    def lnG(tc):
        tc = mp.mpc(tc); y = tc*tc
        return (A*mp.log(abs(y)) + B*mp.log(abs(y*y + 6*y + 25)))/C - mp.log(abs(25 - y))
    best_phys = None; counts = []
    for (x0, y0), (x1, y1) in (((0, 0), (sx, sy)), ((sx, sy), (-1, 2))):
        tx = x0 + u*(x1 - x0); ty = y0 + u*(y1 - y0)
        p1, p2, p3 = [sp.Poly(p, u) for p in moduli(tx, ty)]
        R = A*p1.diff()*p2*p3 + B*p2.diff()*p1*p3 - C*p3.diff()*p1*p2
        R = R.sqf_part()
        g = sp.gcd(R, (p1*p2).sqf_part()); R = sp.div(R, g)[0]            # remove zeros of G itself
        for e in (sp.Poly(u, u), sp.Poly(u - 1, u)):
            while R.eval(e.nroots()[0] if False else (0 if e == sp.Poly(u, u) else 1)) == 0: R = sp.div(R, e)[0]
        n = R.count_roots(0, 1); counts.append(n)
        cand = [mp.mpf(1)]                                                # u = 1 end of each segment (G=0 at t=0 and t=w)
        if (x0, y0) != (0, 0): cand.append(mp.mpf(0))
        for iv, mult in R.intervals(eps=sp.Rational(1, 10**40), inf=0, sup=1):
            cand.append((mp.mpf(sp.Float(iv[0], 45)) + mp.mpf(sp.Float(iv[1], 45)))/2)
        for uu in cand:
            tc = mp.mpc(mp.mpf(sp.Float(x0, 45)) + uu*mp.mpf(sp.Float(x1 - x0, 45)), mp.mpf(sp.Float(y0, 45)) + uu*mp.mpf(sp.Float(y1 - y0, 45)))
            if abs(tc - mp.mpc(-1, 2)) < mp.mpf(10)**-30: continue
            v = lnG(tc)
            if best_phys is None or v > best_phys[0]: best_phys = (v, tc)
    # circle t = 5 + rho (c + i sn), sn^2 = 1 - c^2
    c, sn = sp.symbols('c sn', real=True)
    polys = []
    for p in moduli(5 + rho*c, rho*sn):
        p = sp.expand(p.subs(sn**2, 1 - c**2))
        while p.has(sn): p = sp.expand(sp.Poly(p, sn).as_expr().subs(sn**4, (1 - c**2)**2).subs(sn**2, 1 - c**2))
        # reduce all even powers of sn
        pp = sp.Poly(p, sn) if p.has(sn) else None
        polys.append(sp.Poly(p, c))
    p1, p2, p3 = polys
    R = (A*p1.diff()*p2*p3 + B*p2.diff()*p1*p3 - C*p3.diff()*p1*p2).sqf_part()
    for e in (-1, 1):
        while R.eval(e) == 0: R = sp.div(R, sp.Poly(c - e, c))[0]
    ncirc = R.count_roots(-1, 1)
    rr = mp.mpf(sp.Float(rho, 45))
    vc = max((lnG(5 + rr), 5 + rr), (lnG(5 - rr), 5 - rr))
    for iv, mult in R.intervals(eps=sp.Rational(1, 10**40), inf=-1, sup=1):
        cc = (mp.mpf(sp.Float(iv[0], 45)) + mp.mpf(sp.Float(iv[1], 45)))/2
        tc = 5 + rr*mp.mpc(cc, mp.sqrt(1 - cc*cc)); vc = max(vc, (lnG(tc), tc))
    # dense sampling as a blunt cross-check of the root counts
    samp_p = max(lnG(mp.mpc(0, 0) + k*(mp.mpc(float(sx), float(sy)))/4000) for k in range(1, 4001))
    samp_p = max(samp_p, max(lnG(mp.mpc(float(sx), float(sy)) + k*(mp.mpc(-1, 2) - mp.mpc(float(sx), float(sy)))/4000) for k in range(0, 4000)))
    samp_c = max(lnG(5 + rr*mp.expj(mp.pi*k/4000)) for k in range(0, 4001))
    # exact saddles: A Q (25-y) + B y Q' (25-y) + C y Q = 0
    y = sp.symbols('y')
    Q = y**2 + 6*y + 25
    cub = sp.Poly(A*Q*(25 - y) + B*y*sp.diff(Q, y)*(25 - y) + C*y*Q, y)
    rts = [mp.mpc(*map(lambda z: mp.mpf(sp.Float(z, 45)), sp.re(r).evalf(45).as_real_imag()[0:1] + sp.im(r).evalf(45).as_real_imag()[0:1])) for r in cub.nroots(n=45)]
    sad_c = [mp.sqrt(r) for r in rts if abs(r.imag) > 1e-20]; sad_r = [mp.sqrt(r.real) for r in rts if abs(r.imag) <= 1e-20 and r.real > 25]
    tstar = [z if z.imag > 0 else -z for z in sad_c]; tstar = [z for z in tstar if z.real < 0 or True][0]
    tstar = min([z for zz in sad_c for z in (zz, -zz)], key=lambda z: abs(z - mp.mpc(float(sx), float(sy))))
    Ustar = lnG(tstar); Vstar = lnG(sad_r[0])
    print('%s %s: interior stationary counts (segment 0->s, segment s->w, circle) = (%d, %d, %d)' % (name, prof, counts[0], counts[1], ncirc))
    print('   physical sup of ln G on the polygon  = %s at t = %s   (sampled max %s; complex saddle %s has value %s)' % (mp.nstr(best_phys[0], 22), mp.nstr(best_phys[1], 12), mp.nstr(samp_p, 14), mp.nstr(tstar, 14), mp.nstr(Ustar, 22)))
    print('   coefficient sup of ln G on the circle = %s at t = %s   (sampled max %s; real saddle %s has value %s)' % (mp.nstr(vc[0], 22), mp.nstr(vc[1], 14), mp.nstr(samp_c, 14), mp.nstr(sad_r[0], 14), mp.nstr(Vstar, 22)))
    return best_phys[0], vc[0], Ustar, Vstar
zz = analyse('ZZ ', (1, 2, 3), ('-.354009096294', '1.430060559057'), '3.144906477340')
bai = analyse('Bai', (1857, 3714, 5570), ('-.354032364455', '1.430058385615'), '3.143771692563')
for nm, got, claim in (('ZZ physical', zz[0], '-1.1749243079884279'), ('ZZ circle', zz[1], '3.3306778689885822'), ('Bai physical', bai[0], '-1.1745439413100251'), ('Bai circle', bai[1], '3.3319439861782994')):
    print('   %-13s mine %s <= claimed %s : %s (gap %s)' % (nm, mp.nstr(got, 20), claim, got <= mp.mpf(claim), mp.nstr(mp.mpf(claim) - got, 3)))
print('[%.0f s]' % (time.time() - t0))
# ---- deletion cells for the Bai profile: H(x) = {5570x} - {1857x+1/2} - 2{3714x} > 0, slope -3715
fr = lambda x: x - floor(x)
H = lambda x: fr(5570*x) - fr(1857*x + Fr(1, 2)) - 2*fr(3714*x)
bps = sorted({Fr(k, 5570) for k in range(5571)} | {Fr(2*k + 1, 2*1857) for k in range(1857)} | {Fr(k, 3714) for k in range(3715)})
cells = []; pieces = 0
for l, r in zip(bps, bps[1:]):
    mid = (l + r)/2; hl = H(mid) + 3715*(mid - l)                       # right-limit of H at l
    if hl > 0:
        end = min(r, l + hl/3715); pieces += 1
        if cells and cells[-1][1] == l: cells[-1] = (cells[-1][0], end)
        else: cells.append((l, end))
print('Bai deletion set {H>0} in [0,1): %d linear pieces, %d maximal intervals, total length %.9f ; first %s, last %s' % (pieces, len(cells), float(sum(r - l for l, r in cells)), cells[0], cells[-1]))
mass = sum(mp.digamma(mp.mpf(r.numerator)/r.denominator) - mp.digamma(mp.mpf(l.numerator)/l.denominator) for l, r in cells)
S = mass/5570
print('   limiting prime saving per unit n: %s (claimed lower bound 0.21590049791046529; difference %s)' % (mp.nstr(S, 22), mp.nstr(S - mp.mpf('0.21590049791046529'), 3)))
cinf = mp.mpf(7430)/5570 - mp.mpf(4645)/5570*mp.log(2) - S
print('   limiting clearing rate 7430/5570 - (4645/5570) ln 2 - saving = %s (claimed upper bound 0.53999381919888013; difference %s)' % (mp.nstr(cinf, 22), mp.nstr(mp.mpf('0.53999381919888013') - cinf, 3)))
Ec = mp.mpf('1.1745439413100251') - mp.mpf('0.53999381919888013'); Gc = mp.mpf('3.3319439861782994') + mp.mpf('0.53999381919888013')
print('   certified E = %s, G = %s, 1 + G/E = %s  (theorem states 7.101862832356352)' % (mp.nstr(Ec, 18), mp.nstr(Gc, 18), mp.nstr(1 + Gc/Ec, 22)))
lim = 1 + (bai[3] + cinf)/(-bai[2] - cinf)
print('   limiting Bai exponent from the exact saddles and exact digamma mass: %s (README benchmark 7.101862832357; theorem exceeds the limit by %s)' % (mp.nstr(lim, 24), mp.nstr(mp.mpf('7.101862832356352') - lim, 3)))
limzz_c = 4 - mp.mpf(5)/2*mp.log(2) - (mp.digamma(mp.mpf(2)/3) - mp.digamma(mp.mpf(1)/2))
print('   limiting ZZ exponent the same way: %s (Zeilberger-Zudilin 7.103205334137)' % mp.nstr(1 + (3*zz[3] + limzz_c)/(-3*zz[2] - limzz_c), 16))
# intercept
n0 = mp.mpf(2)**12300
bits = (41 + Gc*(n0 + 5570 + 42/Ec))/mp.log(2)
print('   intercept: (41 + G(n0 + 5570 + 42/E))/ln 2 = 2^%s < 2^12305 ; primes used exceed n0/(5570*2^60) = 2^%s > e^8000 = 2^%s' % (mp.nstr(mp.log(bits, 2), 10), mp.nstr(12300 - mp.log(5570, 2) - 60, 8), mp.nstr(8000/mp.log(2), 8)))
# epsilon sensitivity: how much does eps = 2.1e-25 move the exponent?
eps = mp.mpf('2.1e-25'); dc = eps*(mp.mpf(7430)/5570 + 2*sum(1/mp.mpf(float(l)) for l, r in cells[:1])*0)  # leading term only
print('   sensitivity: eps = 2.1e-25 on the lcm term alone shifts the clearing rate by %s, the exponent by about %s' % (mp.nstr(eps*7430/5570, 3), mp.nstr(eps*7430/5570*(1 + Gc/Ec)/Ec, 3)))
