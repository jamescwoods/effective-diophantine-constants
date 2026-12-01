# Round 12, the 4.097 arithmetic floor for the S=70 full-lcm method: my own replay of both dual witnesses
# (floating point, including the eta caps), and random exact tests of the resultant inequalities (2), (3).
import json, sys, numpy as np, random
from math import comb, log, gcd
import sympy as sp
zipdir = sys.argv[1]
def vp(n, p):
    if n == 0: return 10**9
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def content(coeff, p, h):                   # E_p(h; F): coefficient list highest degree first
    d = len(coeff) - 1
    beta = [sum(coeff[d - j]*comb(j, i)*(-49)**(j - i) for j in range(i, d + 1)) for i in range(d + 1)]
    return min(vp(z, p) + i*h for i, z in enumerate(beta) if z)
HP = {7: 2, 5: 2, 2: 4, 3: 1}
def replay(fname):
    data = json.load(open(fname)); N = data['N']; S = data['den']; mu = float(data['mu'])
    x = np.array([(2*i + 1)/N - 1 for i, w in data['sigma']]); w = np.array([w_ for i, w_ in data['sigma']], dtype=float)/S
    assert abs(w.sum() - 1) < 1e-12 and (w >= 0).all()
    rad = 1.0/N
    def pot(l, u):
        dist = np.maximum(0, np.maximum(l - x, x - u)); v = np.maximum(dist, rad)
        return float(np.sum(w*np.log((v + np.sqrt(v*v - rad*rad))/2)))
    g = lambda l: (2/3)*log((49 + l)/48)
    heads = [(7, 2), (5, 2), (2, 4), (3, 1)]
    refined = len(data['eta']) == 9
    levels = [(p, j) for p, u in heads for j in range(1, u + 1)] if refined else heads
    eta = [e/S for e in data['eta']]
    libs = []; tot = 0; caps = [0.0]*len(levels)
    X = sp.Symbol('x')
    for coeff, lam in data['lam']:
        pol = sp.Poly(coeff, X)
        assert pol.is_irreducible and coeff[0] > 0 and gcd(*coeff) == 1
        roots = sorted(float(r) for r in sp.real_roots(pol)); assert len(roots) == len(coeff) - 1 and all(-1 <= r <= 1 for r in roots)
        conts = []
        for jx, (p, h) in enumerate(levels):
            t = content(coeff, p, h); conts.append(t)
            if refined:
                prev = content(coeff, p, h - 1); nex = content(coeff, p, h + 1) - t if (p, h + 1) in levels else 0
                kappa = t - prev - nex; assert kappa >= 0
                caps[jx] += lam/S*kappa
            else: caps[jx] += lam/S*t/h
        libs.append((coeff, lam/S, roots, conts)); tot += (len(coeff) - 1)*lam/S
    assert tot <= 1 + mu + 1e-12 and all(-1e-15 <= e <= c + 1e-12 for e, c in zip(eta, caps))
    def residual(l, u):
        r = mu*pot(l, u) + g(l)
        for coeff, lam, roots, _ in libs: r -= lam*(log(abs(coeff[0])) + sum(log(max(abs(l - q), abs(u - q))) for q in roots))
        return r
    beta = min(residual(-1 + 2*k/N, -1 + 2*(k + 1)/N) for k in range(N))
    for coeff, lam, roots, cont in libs:
        q = sum(mu*pot(r, r) + g(r) for r in roots) + (1 + mu)*log(abs(coeff[0])) - sum(e*t*log(p) for e, t, (p, h) in zip(eta, cont, levels))
        beta = min(beta, q/(len(coeff) - 1))
    Gam = float(np.sum(w*np.log(49 + x + rad))); Z = sum(e*h*log(p) for e, (p, h) in zip(eta, levels))
    margin = 1 + mu + log(72*3**.5) - (mu/2)*Gam + 1.5*beta + .5*Z                    # inequality (7)
    print('%s: mu = %s, %d bins, %d test factors (%s form), sum lambda deg = %.6f <= 1+mu, eta within caps (tightest slack %.2e); beta = %.8f; margin (7) = %.8f'
          % (fname.split('/')[-1], data['mu'], N, len(libs), 'refined' if refined else 'single-scale', tot, min(c - e for e, c in zip(eta, caps)), beta, margin))
replay(zipdir + '/floor/floor_witness.json')
replay(zipdir + '/floor/floor_sharp.json')
print('   claimed margins: 0.00365251 (mu = 4.094) and 0.00074421 (mu = 4.097)')
# random exact tests of v_p Res(F,R) >= E_p(h;F) E_p(h;R)/h  and  >= sum_s kappa_s(F) E_p(s;R)
rng = random.Random(11); X = sp.Symbol('x'); tests = 0; tight = 0
def rpoly():
    # products of small factors, some with roots p-adically close to -49, some with non-integral roots
    p = rng.choice([2, 3, 5, 7]); fs = []
    for _ in range(rng.randint(1, 3)):
        kind = rng.random()
        if kind < .5: fs.append(sp.Poly(rng.choice([1, 1, 2, 3])*X + 49*rng.choice([1, 1, 2, 3]) + rng.choice([-1, 1])*rng.choice([2, 3, 5, 7])**rng.randint(0, 5)*rng.randint(1, 6), X))
        elif kind < .8: fs.append(sp.Poly((X + 49)**2 + rng.choice([2, 3, 5, 7])**rng.randint(1, 4)*rng.randint(1, 5)*(X + 49) + rng.choice([2, 3, 5, 7])**rng.randint(1, 5)*rng.randint(1, 7), X))
        else: fs.append(sp.Poly([rng.randint(-9, 9) for _ in range(rng.randint(2, 4))] + [rng.randint(1, 9)], X))
    f = fs[0]
    for q in fs[1:]: f = f*q
    c = [int(v) for v in f.all_coeffs()]
    gg = gcd(*c); return [v//gg for v in c]
while tests < 3000:
    F, R = rpoly(), rpoly()
    if len(F) < 2 or len(R) < 2 or F[0] == 0 or R[0] == 0: continue
    res = int(sp.resultant(sp.Poly(F, X), sp.Poly(R, X)))
    if res == 0: continue
    mult = rng.choice([1, 1, 2, 6, 49])            # R need not be primitive
    R2 = [mult*c for c in R]; res2 = res*mult**(len(F) - 1)
    for p, h in HP.items():
        EF = [content(F, p, s) for s in range(h + 2)]; ER = [content(R2, p, s) for s in range(h + 1)]
        d = [EF[s] - EF[s - 1] for s in range(1, h + 1)] + [0]
        kap = [d[s] - d[s + 1] for s in range(h)]
        assert all(k >= 0 for k in kap), (F, p)
        lhs = vp(res2, p)
        rhs3 = sum(kap[s - 1]*ER[s] for s in range(1, h + 1)); rhs2 = Fr_ = EF[h]*ER[h]/h
        assert lhs >= rhs3 and lhs >= rhs2 - 1e-12, (F, R2, p, lhs, rhs3, rhs2)
        tests += 1; tight += (lhs == rhs3 and rhs3 > 0)
print('resultant inequalities (2) and (3): %d random exact tests at p = 2,3,5,7 passed; %d of them with equality at a positive value' % (tests, tight))
