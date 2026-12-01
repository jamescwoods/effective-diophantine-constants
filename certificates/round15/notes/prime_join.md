# Large endpoints in the Chebyshev bounds

Appendix B.1, Table 8 of Broadbent, Kadiri, Lumley, Ng and Wilk (arXiv:2002.11068v2,
printed p.26) gives interval rows with upper endpoints b'. Theorem 2 and the
discussion immediately following it (printed p.3) also give the explicit
global example |psi(x)/x-1|<=4.60e-14 for all x>=exp(3000).
Consequently the rows from 100 through 3000 and this single stated global
tail imply |psi(x)/x-1|<=2.45299e-12 at every x>=exp(100). Theorem 13
(3.36), Rosser and Schoenfeld (1962), printed p.71, gives
psi(x)-theta(x)<1.42620 sqrt(x) for x>0. At x>=exp(100) it gives the
two-sided theta error 2.46e-12 as well. This join avoids any inference
from an interval caption alone.

This also globalizes the earlier Round 14 reflected-profile finite-range
prefactor K<2^220 at its previously certified exponent 4.052931321135.
Indeed that finite proof only used the range restriction for the above
prime endpoint estimates: its least arguments exceed 2^180 at N>=2^216.
All its other inequalities and bit losses are then unchanged. This
observation uses the supplied Round 14 theorem and its archived rate table;
Round 15 does not need to re-run that optimization.
