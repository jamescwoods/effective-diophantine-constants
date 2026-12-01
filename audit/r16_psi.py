# psi(t) <= (1+delta) t + offset for all t: my own sieve to 2^29 (the archive's prime_envelope.cpp offsets), and the range above.
import numpy as np, math, time
t0 = time.time(); LIM = 1 << 29
sv = np.ones(LIM//2, dtype=bool); sv[0] = False
for i in range(1, (int(LIM**.5) + 1)//2 + 1):
    if sv[i]: sv[2*i*(i + 1)::2*i + 1] = False
PR = np.concatenate(([2], 2*np.nonzero(sv)[0] + 1)).astype(np.int64); del sv
LG = np.log(PR.astype(np.float64)); TH = np.cumsum(LG.astype(np.longdouble))
# prime powers p^k, k >= 2
qs = []; 
for p in PR[:int(np.searchsorted(PR, int(LIM**.5) + 1))]:
    p = int(p); q = p*p
    while q <= LIM: qs.append((q, math.log(p))); q *= p
qs.sort(); QV = np.array([q for q, _ in qs], dtype=np.int64); QC = np.cumsum(np.array([l for _, l in qs], dtype=np.longdouble))
def psi_at(arr, th_at):
    idx = np.searchsorted(QV, arr, side='right')
    return th_at + np.where(idx > 0, QC[np.maximum(idx - 1, 0)], 0)
psiP = psi_at(PR, TH)                                             # psi at each prime
thQ = TH[np.searchsorted(PR, QV, side='right') - 1]; psiQ = psi_at(QV, thQ)   # psi at each prime power
print('sieve to 2^29: %d primes, %d higher prime powers; psi(2^29)/2^29 = %.9f  [%.0f s]' % (len(PR), len(QV), float(psiP[-1])/LIM, time.time() - t0), flush=True)
claims = dict(zip((4000, 5000, 8000, 10000, 12500, 16000, 20000, 24000), (394, 566, 824, 1081, 1513, 2054, 2812, 3729)))
for d, off in claims.items():
    m1 = float(np.max(psiP - (1 + np.longdouble(1)/d)*PR.astype(np.longdouble))); m2 = float(np.max(psiQ - (1 + np.longdouble(1)/d)*QV.astype(np.longdouble)))
    i = int(np.argmax(psiP - (1 + np.longdouble(1)/d)*PR.astype(np.longdouble)))
    print('   delta = 1/%d: max over t <= 2^29 of psi(t) - (1+delta) t = %.3f (at t = %d); certified offset %d: %s' % (d, max(m1, m2), int(PR[i]), off, 'ok' if max(m1, m2) <= off else 'VIOLATION'))
print('   above 2^29: (A.30) gives psi(t) <= t + max(.94 sqrt(t), 1.93378e-8 t) <= (1 + 1/24000) t once sqrt(t) >= %.0f, i.e. t >= %.4g < 2^29 = %.4g' % (.94*24000, (.94*24000)**2, LIM))
# also the explicit forms used elsewhere: theta(x) >= (1-2e-8) x - 2.37 sqrt(x), psi(x) <= (1+2e-8) x + .94 sqrt(x) for 11 <= x <= 2^29 (tested just before each prime for theta, at each prime for psi)
Pf = PR.astype(np.longdouble)
lowθ = TH[:-1] - (1 - np.longdouble(2e-8))*Pf[1:] + np.longdouble(2.37)*np.sqrt(Pf[1:])        # theta just below the next prime
sel = PR[1:] > 11
print('   min of theta(x) - (1-2e-8)x + 2.37 sqrt(x) just below each prime > 11: %.4f (must be >= 0); max of psi(x) - (1+2e-8)x - .94 sqrt(x) at primes >= 11: %.4f (must be <= 0)' %
      (float(np.min(lowθ[sel])), float(np.max((psiP - (1 + np.longdouble(2e-8))*Pf - np.longdouble(.94)*np.sqrt(Pf))[PR >= 11]))))
print('   max of [psi(x) - theta(x)]/sqrt(x) at prime powers: %.5f (Rosser-Schoenfeld 1.4262)' % float(np.max((psiQ - thQ)/np.sqrt(QV.astype(np.longdouble)))))
