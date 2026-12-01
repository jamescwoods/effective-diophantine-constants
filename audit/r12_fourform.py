# Round 12, four-number form |p + u ln2 + v ln3 + w ln5|: my own recomputation of the two profiles and the (K, mu) rows.
from fractions import Fraction as Fr
import mpmath as mp
from math import ceil
mp.mp.dps = 50
C10 = [[-36,1],[-40,1],[-45,1],[-48,1],[-75,2],[1740,-84,1],[-140,3],[8880,-424,5],[7020,-337,4],[19440,-930,11]]
W10 = [43155706560,57982291657,37789785260,33737333778,1863072213,2242037842,2217522,2978031,89258127,28359448]
C14 = C10 + [[59940,-2871,34],[19200,-925,11],[49680,-2373,28],[124416,-5976,71]]
W14 = [43146692917,57974891460,37791104900,33756558715,1882178176,2227441182,4737365,2276047,90945791,23407999,466492,1164241,222206,34485]
def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v
def ev(c, x): return sum(ci*x**i for i, ci in enumerate(c))
def run(name, COEFF, WNUM, R, claims, tails):
    W = [Fr(a, 10**11) for a in WNUM]; B = sum(len(c) - 1 for c in COEFF)
    # credit lemma: sum W_i min_j (v_p(c_j) + r j) >= r at (2,4), (3,2), (5,1)  [endpoints 36,40,45,48 have lcm 720 = 2^4 3^2 5]
    cred = {(p, r): sum(w*min(vp(c, p) + r*i for i, c in enumerate(z) if c) for w, z in zip(W, COEFF)) for p, r in ((2, 4), (3, 2), (5, 1))}
    assert all(v >= r for (p, r), v in cred.items())
    deg = sum((len(z) - 1)*w for z, w in zip(COEFF, W)); assert 1 < deg < 2
    # real roots all in [36,48], positive leading coefficients
    roots = []
    for z in COEFF:
        rs = mp.polyroots([mp.mpf(c) for c in z[::-1]], maxsteps=200, extraprec=200)
        assert all(abs(mp.im(r)) < mp.mpf(10)**-30 and 36 <= mp.re(r) <= 48 for r in rs) and z[-1] > 0
        roots += [mp.re(r) for r in rs]
    roots.sort()
    lg = lambda x: sum(mp.mpf(w.numerator)/w.denominator*mp.log(abs(ev(z, x)), 2) for w, z in zip(W, COEFF)) - mp.log(abs(x), 2)
    # one maximum in each gap between consecutive roots (x d/dx log is strictly decreasing between roots)
    peaks = []
    for a, b in zip(roots, roots[1:]):
        if b - a < mp.mpf(10)**-20: continue
        dl = lambda x: sum(mp.mpf(w.numerator)/w.denominator*sum(i*ci*x**(i - 1) for i, ci in enumerate(z) if i)/ev(z, x) for w, z in zip(W, COEFF)) - 1/x
        lo_, hi_ = a + (b - a)*mp.mpf(10)**-12, b - (b - a)*mp.mpf(10)**-12
        assert dl(lo_) > 0 > dl(hi_)
        for _ in range(170):
            mid = (lo_ + hi_)/2
            if dl(mid) > 0: lo_ = mid
            else: hi_ = mid
        xs = (lo_ + hi_)/2
        peaks.append(lg(xs))
    mx = max(peaks)
    Rm = mp.mpf(R.numerator)/R.denominator
    circ = lg(-Rm)
    verts = [Fr(-z[1], 2*z[2]) for z in COEFF if len(z) == 3]
    F0 = mp.mpf(1)
    for z in COEFF:
        m = max(abs(ev(z, v)) for v in [Fr(36), Fr(48)] + verts); F0 *= max(1, mp.mpf(m.numerator)/m.denominator)**2
    U = mp.log(mp.mpf(34*12)/36*F0, 2); V = mp.log(mp.fprod(abs(ev(z, -Rm))**2 for z in COEFF), 2)
    print('%s: %d factors, total degree %d, weighted degree %.6f; credits %s; %d interior maxima, max log2 profile %s; log2 C(-R) = %s at R = %s' %
          (name, len(COEFF), B, float(deg), {k: round(float(v), 4) for k, v in cred.items()}, len(peaks), mp.nstr(mx, 12), mp.nstr(circ, 12), R))
    ln2 = mp.log(2)
    def row(delta, A):
        l = (1 + delta)/ln2; c = (2*B*(1 + delta) + A)/ln2
        h = -mx - l; j = circ + l; mu = j/h
        return int(mp.ceil(2 + c + V + j + mu*(2 + c + U))), mu, h, c, U
    for d, K0, mu0 in claims:
        delta = mp.mpf(1)/d
        A = mp.mpf(827) if d == 8000 else mp.mpf('1.42620')**2/(4*(delta - mp.mpf('0.0000000193378')))
        K, mu, h, c, U_ = row(delta, A)
        print('   all H, delta 1/%d: K = %d (claimed %d), mu = %s (claimed %s) %s' % (d, K, K0, mp.nstr(mu, 11), mu0, 'ok' if K <= K0 and mu <= mp.mpf(mu0) else 'MISMATCH'))
    for cap, d, A, nmin, K0, mu0, eff0 in tails:
        K, mu, h, c, U_ = row(mp.mpf(1)/d, mp.mpf(A))
        assert h*nmin < 2**cap + c + U_ + 2
        eff = mu + mp.mpf(max(0, K))/2**cap
        print('   tail log2 log2 height %d, delta 1/%d, intercept %d: K = %d (claimed %d), mu = %s (claimed %s), effective %s (claimed %s) %s' % (cap, d, A, K, K0, mp.nstr(mu, 11), mu0, mp.nstr(eff, 11), eff0, 'ok' if K <= K0 and eff <= mp.mpf(eff0) else 'MISMATCH'))
    return mx, circ
run('ten-factor form', C10, W10, Fr(5226, 100),
    [(8000, 20874, '14.54871251'), (100000, 1144861, '14.54371009'), (1000000, 11630180, '14.54331874'), (3000000, 36318061, '14.54328975'), (40000000, 2013878546, '14.54327634')],
    [(23, 7500, -141, 16000000, -840, '14.54907513', '14.54907513'), (24, 10500, 26, 32000000, 2906, '14.54741758', '14.54759079')])
run('fourteen-factor form', C14, W14, Fr(52266, 1000),
    [(8000, 22452, '14.54863509'), (100000, 1146432, '14.54363251'), (1000000, 11631699, '14.54324114'), (3000000, 36319457, '14.54321215'), (40000000, 2013870069, '14.54319874')],
    [(23, 7500, -141, 16000000, 738, '14.54899772', '14.5490857'), (24, 10000, -136, 32000000, 850, '14.5475473', '14.54759796')])
# headline 2^-1145000 H^-14.544 follows from the row (1144861, 14.54371009)
print('headline: K = 1,144,861 <= 1,145,000 and 14.54371009 <= 14.544: True')
# linear algebra of the substitution: (A1,A2,A3) = (2u+3v+5w, 3u+5v+7w, 2u+3v+4w) reproduces u ln2 + v ln3 + w ln5 from L_i = ln(40/36), ln(45/40), ln(48/45)
L = [mp.log(mp.mpf(40)/36), mp.log(mp.mpf(45)/40), mp.log(mp.mpf(48)/45)]
import itertools
ok = all(abs((2*u+3*v+5*w)*L[0] + (3*u+5*v+7*w)*L[1] + (2*u+3*v+4*w)*L[2] - (u*mp.log(2) + v*mp.log(3) + w*mp.log(5))) < mp.mpf(10)**-40 for u, v, w in itertools.product(range(-2, 3), repeat=3))
print('substitution identity on 125 integer triples: %s ; determinant %d ; sum |A_i| <= 34 H: %s' % (ok, 2*(5*4-7*3) - 3*(3*4-7*2) + 5*(3*3-5*2), all(abs(2*u+3*v+5*w)+abs(3*u+5*v+7*w)+abs(2*u+3*v+4*w) <= 34*max(abs(u),abs(v),abs(w)) for u, v, w in itertools.product(range(-3, 4), repeat=3))))
