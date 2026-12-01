# Round 13, component 1 (rates): physical/coefficient/clearing rates, prime masses, exponents and losses.  My own code.
from fractions import Fraction as Fr
from math import floor, ceil
import mpmath as mp
mp.mp.dps = 60
SL = mp.mpf(10)**-45
exec(open('logdel13.py').read().split("def isprime")[0])        # my own frac, E, chambers (defined in logdel13.py)
def M(x): return mp.mpf(x.numerator)/x.denominator
def rates(B, R):
    a = (B - 1)//2; b = B - a
    # stationary cubic of ln[t^(a/B)|t-25|^(b/B)|t-49|^(b/B)/(1225-t)]
    def g(t): return a*(t - 25)*(t - 49)*(1225 - t) + b*t*(t - 49)*(1225 - t) + b*t*(t - 25)*(1225 - t) + B*t*(t - 25)*(t - 49)
    sg = lambda v: (v > 0) - (v < 0)
    pts = [Fr(1, 10**9), Fr(25), Fr(49), Fr(1225), Fr(10**7)]
    signs = [sg(g(p)) for p in pts]
    assert signs[0] != signs[1] and signs[1] != signs[2] and signs[3] != signs[4], signs   # three sign changes: all three real roots located
    def prof(t): return (a*mp.log(abs(t), 2) + b*mp.log(abs(t - 25), 2) + b*mp.log(abs(t - 49), 2))/B - mp.log(1225 - t, 2)
    roots = [mp.findroot(lambda t: g(t), (lo, hi), solver='anderson') for lo, hi in ((1, 24), (26, 48))]
    assert 0 < roots[0] < 25 < roots[1] < 49
    U = max(prof(r) for r in roots) + SL
    T = (35 + R)**2
    V = (a*mp.log(T, 2) + b*mp.log((T - 25)*(T - 49), 2))/B - mp.log(R*(70 + R), 2) + SL
    text = mp.findroot(lambda t: g(t), (1300, 9000), solver='anderson'); Ropt = mp.sqrt(text) - 35
    Vopt = (a*mp.log(text, 2) + b*mp.log((text - 25)*(text - 49), 2))/B - mp.log(text - 1225, 2)
    return U, V, roots, Ropt, Vopt
LOG2E_hi = 1/mp.log(2) + mp.mpf(10)**-40; LN2_lo = mp.log(2) - mp.mpf(10)**-40
print('--- practical certificate (N >= 2^70, s <= 2^18, theta within [1-5e-8, 1+2.361e-8] beyond 2^52 > e^35)')
for B, R in ((23, mp.mpf('24.364')), (25, mp.mpf('24.43')), (27, mp.mpf('24.486'))):
    a = (B - 1)//2; b = B - a; ch = chambers(B)
    U, V, roots, Ropt, Vopt = rates(B, R)
    cut = 2**18; N0 = 2**70; grid = 10**22; credit = 0; k = 0
    lerr, uerr = Fr(5, 10**8), Fr(2361, 10**11)
    for w in range(0, cut, B):
        for l, h in ch:
            lo = max(Fr(B, B + 1), w + l); hi = min(w + h, Fr(cut))
            if lo >= hi: continue
            k += 1; credit += max(0, floor(grid*((1 - lerr)/lo - (1 + uerr)/hi)))
    s = Fr(credit, grid)
    err = Fr((k + 10)*72 + 9, N0)
    c2 = Fr(4*B - 7*b, B)
    clearing = M(c2) + (M((1 + uerr)*Fr(B + 1, B) - s + err))*LOG2E_hi
    h = -U - clearing; G = V + clearing; nu = G/h
    loss = int(mp.ceil(25 + G*(N0 + 2*B) + 18*nu))
    nodel = (V + M(c2) + M(Fr(B + 1, B))*LOG2E_hi)/(-U - M(c2) - M(Fr(B + 1, B))*LOG2E_hi)
    print('B=%d: U=%s V=%s (optimal radius %s gives %s) 2-adic %s | mass %s over %d intervals | clearing %s | exponent %s | loss %d (bits %d) | without deletion %s'
          % (B, mp.nstr(U, 11), mp.nstr(V, 11), mp.nstr(Ropt, 9), mp.nstr(Vopt, 11), float(c2), mp.nstr(M(s), 10), k, mp.nstr(clearing, 11), mp.nstr(nu, 11), loss, loss.bit_length(), mp.nstr(nodel, 7)))
print('--- limiting certificate (N >= 2^216, T = 2^60 periods, theta within 2.46e-12 beyond 2^150 > e^100)')
for B, R in ((23, mp.mpf('24.363899')), (25, mp.mpf('24.429528')), (27, mp.mpf('24.485727'))):
    a = (B - 1)//2; b = B - a; ch = chambers(B)
    U, V, roots, Ropt, Vopt = rates(B, R)
    J = 2**13; T = 2**60; unit = 10**24; tot = 0
    for l, r in ch:
        assert l >= Fr(B, B + 1)
        for z in range(J): tot += floor(unit*(1/(B*z + l) - 1/(B*z + r)))
        tot += floor(unit*(r - l)/B*(1/(B*J + r) - 1/(B*T + r)))
    s = Fr(tot, unit); eps = Fr(246, 10**14); N0 = 2**216
    assert Fr('2.45299e-12') + Fr('1.4262')/2**75 < eps
    ero = eps*(sum(1/l + 1/r for l, r in ch) + Fr(2*len(ch), B)*(1 + 60*Fr('.69314718057')))
    save = s - ero
    per = Fr((len(ch)*T + 10)*218 + 9, N0)
    c2 = Fr(4*B - 7*b, B)
    C = M(c2) + M((1 + eps)*Fr(B + 1, B) - save + per)/LN2_lo
    h = -U - C; G = V + C; nu = G/h; K = int(mp.ceil(25 + G*(N0 + 2*B) + 18*nu))
    # exact infinite-period mass for comparison (digamma form): sum_z [1/(Bz+l) - 1/(Bz+r)] = (psi(r/B) - psi(l/B))/B
    exact = sum((mp.digamma(M(r)/B) - mp.digamma(M(l)/B))/B for l, r in ch)
    print('B=%d: mass lower %s (true infinite-T mass %s) | exponent %s | loss bits %d (< 2^220: %s)' % (B, mp.nstr(M(save), 13), mp.nstr(exact, 13), mp.nstr(nu, 16), K.bit_length(), K < 2**220))
print('headline checks: 4.052934778 >= practical B=27 ; 4.052931483266 >= limiting B=27 ; 2^70*G for B=27 ~ %s' % mp.nstr(mp.mpf(2)**70*8.494911, 6))
