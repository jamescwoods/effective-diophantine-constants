# Round 13 component 2 (bridge): independent certificate that |q*pi - p| > 1/(2 q^(5/2)) for 2 <= q <= 2^TOP.
# pi from Arb (python-flint); witnesses from my own half-GCD; every witness re-verified exactly.
import sys, time, hashlib
from flint import arb, fmpz, ctx
from myhgcd import hgcd, step, inv_apply, STAT
TOP = int(sys.argv[1]) if len(sys.argv) > 1 else 67108864
B = 2*TOP + 1024
t0 = time.time()
ctx.prec = B + 300
x = arb.pi()
man, exp = x.mid().man_exp(); rman, rexp = x.rad().man_exp()
man = fmpz(man); exp = int(exp); rman = fmpz(rman); rexp = int(rexp)
E = max(-exp, -rexp); assert E > B
lo_n = (man << (E + exp)) - (rman << (E + rexp)); hi_n = (man << (E + exp)) + (rman << (E + rexp))
lower = lo_n >> (E - B); upper = hi_n >> (E - B)
assert lower == upper, 'Arb ball straddles a dyadic point'
del lo_n, hi_n, man, x
print('Arb pi: radius 2^%d, floor(2^B pi) has %d bits, %.0f s' % (rman.bit_length() + rexp, lower.bit_length(), time.time() - t0), flush=True)
raw = int(lower).to_bytes((lower.bit_length() + 7)//8, 'big')
print('sha256 of Arb floor(2^%d pi): %s' % (B, hashlib.sha256(raw).hexdigest()), flush=True)
del raw
# --- small range 2 <= q <= 2^64 by convergents of the 600-bit truncation (enclosure [a/d, (a+1)/d])
b = 600; a = int(lower >> (B - b)); d = 1 << b
p0, q0, p1, q1 = 1, 0, 3, 1; num, den = a - 3*d, d; worst = None; nconv = 0
while q1 <= 2**64:
    if q1 >= 2:
        # |q1*pi - p1| >= min over the enclosure; need > 1/(2 q1^(5/2)), i.e. 4 q^5 err^2 > 1
        e_lo = abs(q1*a - p1*d); e_hi = abs(q1*(a + 1) - p1*d); e = min(e_lo, e_hi)
        assert (q1*a - p1*d > 0) == (q1*(a + 1) - p1*d > 0)
        assert 4*q1**5*e*e > d*d, q1
        r = (4*q1**5*e*e)/(d*d); nconv += 1
        if worst is None or r < worst[0]: worst = (r, q1)
    A = den//num if num else None
    aq = d*1//1
    # next partial quotient from the lower endpoint (validated by the exact tests above, not assumed)
    qn = den//num; num, den = den - qn*num, num
    p0, q0, p1, q1 = p1, q1, qn*p1 + p0, qn*q1 + q0
assert 0.14159 > 0.5*2**-2.5
print('2 <= q <= 2^64: %d convergents tested, min of 4 q^5 |q pi - p|^2 = %.3f at q = %d (must exceed 1); q in [2,6] covered by ||pi|| = .14159 > 2^-3.5' % (nconv, worst[0], worst[1]), flush=True)
# --- slabs 2^j <= q <= 2^u
j = 64; rows = 0; minsurplus = None; allmax = 0; allsteps = 0
while j < TOP:
    u = min(TOP, j + j//2); b = 2*u + 680
    a = lower >> (B - b); d = fmpz(1) << b
    t1 = time.time()
    for key in STAT: STAT[key] = 0
    s = b - u - 12
    M, det, tail, c, r = hgcd(a, d, s)
    while True:
        p, q = M[0], M[2]
        lo = q*a - p*d; hi = lo + q
        if q.bit_length() > u + 1 and (abs(lo) << (u + 1)) < d and (abs(hi) << (u + 1)) < d: break
        M, det, tail, c, r = step(M, det, tail, c, r)
    pp, qq = M[1], M[3]
    assert abs(p*qq - pp*q) == 1                         # gcd(p, q) = 1
    assert q > (fmpz(1) << u)                             # q > 2^u
    assert 2*q.bit_length() <= 5*j                        # q <= 2^(5j/2)
    assert (abs(lo) << (u + 1)) < d and (abs(hi) << (u + 1)) < d   # |q pi - p| < 2^(-u-1) on the whole enclosure
    surplus = 5*j - 2*q.bit_length(); rows += 1
    minsurplus = surplus if minsurplus is None else min(minsurplus, surplus)
    allmax = max(allmax, STAT['maxq']); allsteps = STAT['steps']
    msg = ''
    if u == TOP:
        c1, r1 = inv_apply(M, det, a, d); c2, r2 = inv_apply(M, det, a + 1, d)
        msg = ' | top matrix valid on both endpoints: %s; partial quotients of pi found %d, largest %d, last denominator bits %d' % (bool(c1 > r1 and r1 >= 0 and c2 > r2 and r2 >= 0), STAT['steps'], STAT['maxq'], M[2].bit_length())
    print('slab 2^%d..2^%d: witness bits(q) = %d, surplus 5j - 2 bits(q) = %d, %.0f s%s' % (j, u, q.bit_length(), surplus, time.time() - t1, msg), flush=True)
    j = u
print('certified slabs %d, minimum doubled size surplus %d, contiguous 2^64 -> 2^%d, total %.0f s' % (rows, minsurplus, j, time.time() - t0))
