# Locate and verify directly the very large partial quotient of ln 3 reported by my bridge.
import sys, time
from flint import arb, fmpz, ctx
from myhgcd import hgcd, step, inv_apply, STAT, BIG
TARGET = 2225253565
def run(bits_lo, bits_hi):
    """is TARGET among partial quotients with denominators between 2^bits_lo and 2^bits_hi? returns (found, matrix before it)"""
    b = 2*bits_hi + 680
    ctx.prec = b + 300
    x = arb(3).log()
    man, exp = x.mid().man_exp(); man = fmpz(man); exp = int(exp)
    a = (man << (b + exp)) if b + exp >= 0 else (man >> (-(b + exp)))
    d = fmpz(1) << b
    return a, d, b
lo, hi = 4194304, 16777216
# bisection on the denominator size using the half-GCD statistics
while hi - lo > 4096:
    mid = (lo + hi)//2
    a, d, b = run(lo, mid)
    for k in STAT: STAT[k] = 0
    BIG.clear()
    M, det, tail, c, r = hgcd(a, d, b - mid)
    found = BIG.get(TARGET, 0) > 0
    print('denominators up to about 2^%d: target seen: %s (undo %d)' % (M[2].bit_length(), found, STAT['undo']), flush=True)
    if found: hi = mid
    else: lo = mid
# walk single steps through the located window
a, d, b = run(lo, hi + 4096)
M, det, tail, c, r = hgcd(a, d, b - lo + 64)
while M[2].bit_length() < hi + 4096:
    q = int(c // r)
    if q == TARGET:
        p_n, q_n = M[0], M[2]
        ctx.prec = 2*q_n.bit_length() + 400
        err = abs(arb(q_n)*arb(3).log() - arb(p_n))
        ratio = 1/(err*arb(q_n))                         # should be about TARGET
        print('convergent denominator has %d bits; direct Arb evaluation: 1/(q_n |q_n ln3 - p_n|) = %s' % (q_n.bit_length(), ratio.str(20)))
        print('index of this partial quotient about %d' % (STAT['steps']))
        break
    M, det, tail, c, r = step(M, det, tail, c, r)
else:
    print('not found in the window')
