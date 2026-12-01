# Prime deletion for the three moment rows

Use the parameter names of the certificate: the continuum scale is n=5570N,
A=1857N and B=3714N, with y=t². The three numerators are 5y^(A+j) Q(y)^B,
0≤j≤2, Q(y)=y²+6y+25. The denominator is (25−y)^(n+1).

**The interval test.** For an odd prime p>5, set a=A mod p, b=B mod p, c=n mod p. In the rational function field of characteristic p, the integrand factors as a p-th power times

    y^(a+j) Q(y)^b (25−y)^(p−1−c).

Indeed each quotient of an exponent by p produces a p-th power, and one extra p-th power of the denominator leaves exactly the displayed residual. Its y-exponents are contained between a+j and a+j+2b+p−1−c. In t the derivative of a polynomial covers any monomial t^(2k) except when k=(p−1)/2 mod p, because one may integrate using 1/(2k+1). Multiplication by a p-th power commutes with differentiation. The indexed rational differential is therefore exact whenever the indicated y-interval avoids the exceptional class. In the rational partial fraction decomposition this forces every coefficient of a pole of order kp+1 to vanish modulo p, and likewise every polynomial-part coefficient of degree kp−1. This follows by taking Laurent derivatives at each pole and differentiating the polynomial part at infinity. For p² above the lcm cutoff this removes p from the required lcm simultaneously in the three moment rows, as in rank/proof.md.

The term 1/2 is **inside** the fractional-part brackets:
if {n/p}−{A/p+1/2}−2{B/p}>(j+1)/p, the exceptional class is avoided. Indeed when a<p/2 the displayed condition forces the top y-exponent smaller than (p−1)/2. When a>p/2 the starting y-exponent exceeds (p−1)/2 and the top is smaller than (3p−1)/2. With extra factors P_i(y)^E_i of degrees d_i, the same proof subtracts Σd_i{E_i/p} from the left side. Any favourable cancellation inside this support interval is additional to this test. The all-support implementation includes 5,937 direct finite checks with two base and one extra factor.

**Effective lower bound for the Bai deletion.** Write x={N/p} and H(x)={5570x}−{1857x+1/2}−2{3714x}. Split [0,1] at j/1857, j/3714, j/5570 and (j+1/2)/1857. Keep the part where H is positive. Within each open cell H has slope −3715, so cutting away 2^(−108) from both ends leaves H≥3715·2^(−108). The exact rational partition has 2,784 retained cells (l,u). All l>1/(2·5570). Use primes in

    N/(j+u) < p ≤ N/(j+l),     0≤j<T=2^60.

They are disjoint. For n≥2^12300 every such p exceeds 2^12000 and p² exceeds the lcm cutoff 2n (since p≥n/(5570T)). The room test holds simultaneously at j=0,1,2 of the moment construction; the letter j in the prime interval instead numbers the unit periods. Every counted p is within the paid lcm since the first cell begins beyond x=1/(2·1857): for 0≤x<1/(2·1857), if no fractional part has wrapped then H=−1/2−3715x<0; before x=1/(2·1857) any wrap of 5570x only decreases H. This gives p≤3714N<n. Uniformly on all interval endpoints, |θ(x)−x|≤εx with ε=2.1·10^(−25). Broadbent–Kadiri–Lumley–Ng–Wilk, arXiv:2002.11068v2, Appendix B Table 8, printed p.26 (row 8000 and subsequent decreasing rows), gives relative ψ error at most 1.97611·10^(−25) beyond exp(8000). Rosser–Schoenfeld (1962), Theorem 13, inequality (3.36), printed p.71, bounds ψ−θ<1.42620√x. The elementary atanh sum verifies 12000 ln2>8000, and 1.42620·2^(−6000)<10^(−26). This proves the displayed bound on θ. It also bounds ψ on the lcm range. For each retained interval the normalized accumulated endpoint error through T is at most ε(4·5570+122)/5570, since j=0 gives two terms below 2·5570, and Σ_(1≤j<T)1/j≤1+ln T.

The mass integral over all periods for one cell, before the factor 1/5570, is Σ_(j≥0)(1/(j+l)−1/(j+u)). Sum the first 24 periods exactly, rounding down to the grid 10^(−32). For j≥24 the geometric expansion in 1/(j+1) has nonnegative coefficient (1−l)^k−(1−u)^k at degree k+1. Retain k=1,…,15. Each needed zeta tail is bounded below by direct integer summation through 1,000,000 for k=1, 40,000 for k=2, or 1,500 otherwise, followed by the integral from the first omitted integer to infinity. Removing all j≥T costs at most 1/T over the entire collection, by integrating 1/x² on [T,∞). Thus

    ln Φ_n / n > 0.21590049791046529.

With the full 2 and 5 pole normalization proved in rank/proof.md, the simultaneous clearing factor satisfies

    ln C_n < 0.53999381919888013 n + 12.

Indeed the lcm index is ≤(7430/5570)n+4 and the dyadic saving is (5B−5n/2)ln 2. The leading factor 25, the fixed exponent 4, the floor in the dyadic gain and the four lcm units together cost less than 12 nats.

**Search outside Bai's parameters.** The optional aux_search.py numerically screens rational shapes near the published point, integer linear and quadratic polynomials and the stationary cubic of the Zeilberger–Zudilin point. It computes the limiting integral of the corrected window with a digamma sum, prices the local Taylor content, and tracks perturbed nearby stationary values. This floating calculation does not certify an exponent and gives no global optimality result. The frozen run uses arguments 300 1200 5570 and covers 326,487 profile–factor pairs. The best nominal choice has exponent 7.10708655. In particular, replacing three small units of y by one of the cubic moves the lower half-phase cutoff, which can cost substantially more than the contour saving. At helper exponent 1/11140 of the pole power, the lower-window mass drops by roughly 0.00218.

**All positive denominators.** From the rational enclosures for the physical contour and residue circle in piarch/contours.py take α=−1.1745439413100251 and β=3.3319439861782994. With κ=.53999381919888013, E=−α−κ and G=β+κ, the archimedean fixed factors for j≤2, the 5 prefactor of the differential and the fixed losses in the previous paragraph give |cleared I_j|<exp(40−En), |cleared B_j|<exp(40+Gn), where I_j=A_j+B_jπ. Take the least multiple n of 5570 at or above 2^12300+(log q+42)/E. Then q|cleared I_j|<1/2. The moment independence proof at this same n gives a j for which the integer q·cleared A_j+p·cleared B_j is nonzero. Its absolute value is at most q|cleared I_j|+|cleared B_j|·|p−qπ|, so |p−qπ|>exp(−41−Gn). Since n<2^12300+(log q+42)/E+5570, it follows for every positive integer q and every integer p that

    |qπ−p| > 2^(−2^12305) q^(−6.101862832356352).

The rational verifier checks the intercept and G/E+1<7.101862832356352. Bai's unrounded variational value is 7.1018628323563507957… . Thus this is an effective match at the stated precision. No decrease in his underlying asymptotic rate follows from this particular certificate.
