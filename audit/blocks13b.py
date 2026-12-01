# driver: literal Bai blocks by direct computation mod p (uses my functions from blocks13.py)
import sys, time
from blocks13 import modular_all, support_ok, primes_upto
t0 = time.time()
claimed = {1: (919, 150), 2: (1710, 290), 3: (2463, 409), 4: (3184, 525), 5: (3893, 644), 6: (4587, 755), 7: (5271, 866), 8: (5957, 987)}
for N in map(int, sys.argv[1:]):
    A, B, C = 1857*N, 3714*N, 5570*N; D = max(C, 2*(A + 2*B - C) + 4)
    ps = [p for p in primes_upto(D) if p > 5 and p*p > D]
    dele = miss = wrong = 0
    for p in ps:
        s_ = support_ok(A, B, C, p); m_ = not any(modular_all(N, p))
        dele += m_; miss += (m_ and not s_); wrong += (s_ and not m_)
    print('block %d: prime tests %d, joint deletions %d (claimed %s), removable but missed by the support test %d, support test wrong %d  [%.0f s]' % (N, len(ps), dele, claimed[N], miss, wrong, time.time() - t0), flush=True)
