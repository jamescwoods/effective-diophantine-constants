# Four simultaneous reflected moments for 1, log 2, log 3, log 7

The reflected intervals come from Bondareva–Luchin–Salikhov, *Mathematical Notes* **107** (2020), 404–412, DOI 10.1134/S0001434620030049. The Russian article's Theorem 1 states the simultaneous sufficiently-large-height exponent 35.00999..., on its p. 366. The polynomial list and finite-index proof here are specified independently. Every entry of `candidate.json` gives a polynomial in ascending powers of z and a rational weight (integer divided by scale); the radius in the file is an exact terminating decimal.

Put S=3315, h=S/2, z=x(S-x), and c=h². Use intervals between h,1755,1768,1785 and twice the integral over each interval. Their three logarithms in the primitive of the rational differential are the differences of log(x/(S-x)), hence log(9/8), log(64/63), log(49/48). Their prime exponent matrix in 2,3,7 has determinant of absolute value one; the sum of all absolute entries of its inverse is 59.

Write the polynomials as F_i and their weights as w_i. The first four are S²−4z and the three factors E−z at the integer upper endpoints E=x(S−x). For n≥1 let t_i=ceil(n w_i) on these four, and t_i=2ceil(n w_i/2) on every later factor. The common numerator N is the product of F_i(z) to the t_i. For j=0,1,2,3 integrate

    2 (S²−4z)^j N(z) dx / z^(n+1).

The endpoint factors have constant sign in each open interval; the other factors have even exponents. Even if an auxiliary root lies in an interval, the density has one sign away from its finite zero set.

The frozen profile has 25 factors with 71 interior stationary points. For integer coefficients and H=max(|u|,|v|,|w|)≥1, its sharpest certified bound for |p+u log2+v log3+w log7| is 2^(−2^4336) H^(−32.343272197). A much smaller prefactor penalty gives 2^(−549601367) H^(−32.343274273). The finite prime mesh yields both 2^(−115686) H^(−32.370127906) and 2^(−148687) H^(−32.354009292). The joined bound is |k log2−m log7|≥log(8/7) m^(−32.361637622), with equality only at (3,1). The conservative presentations using exponents 32.344, 32.38 and 32.37 respectively follow by monotonicity.

## Rank and coefficient with one Möbius change of variables

For a polynomial F of degree d define H_F(v)=(1−v)^(2d) F(−S²v/(1−v)²). The profile audit checks individually, coefficient by coefficient, that all coefficients of H_F are strictly positive or all strictly negative. This test permits some of the auxiliary factors to have nonreal roots. It also holds for F=z−t with 0<t≤h², since the coefficients are −t, 2t−S², −t.

Let Q be a combination of the four moment insertions. If it kills all three interval integrals and is nonzero, it changes sign as a function of z in each of three disjoint intervals, by the integral sign property and strict monotonicity of z. Its degree is exactly three; all three roots belong to (0,h²). Consequently H_Q has strict common coefficient sign. For D=deg(NQ)≥n the residue a at x=0 of (NQ)(z) dx/z^(n+1) equals

    (−1)^n S^(−2n−1) [v^n] H_N(v)H_Q(v)/(1−v)^(2(D−n)).

Indeed the substitution v=−x/(S−x) gives z=−S²v/(1−v)² and dx=−S dv/(1−v)². The series on the right has strict uniform-sign coefficients through at least degree n. Thus a≠0. In partial fractions, the two simple poles contribute a log(x/(S−x)), because of reflection symmetry. The doubled intervals have common logarithmic coefficient A=2a. A linear combination annihilating the four rational columns (A, the three rational parts) would annihilate all three integrals and this residue; hence these four rows have rank four at every n.

Conversely, for a single moment Q=(S²−4z)^j, evaluate the same signed-power-series coefficient bound at v=R/(S+R) in (0,1), where R is specified in the profile. This gives the exact estimate

    |A| ≤ (2/S) |N(y)(S²−4y)^j| / |y|^n,   y=−R(S+R).

It is an absolute majorization with all the series terms of one sign. No saddle approximation enters. The code also checks the displayed radius is inside the original small-radius guard, although this coefficient proof only needs its positivity.

## Endpoint and lcm clearing

Away from S the only primes that can occur in evaluating partial fractions are the prime divisors of the integer endpoints or their reflections. These are in P={2,3,5,7,13,17}. The first doubled interval is the integral on [1560,1755] by reflection and has integer endpoints too. For p in P let r_p be the largest valuation of S and the integer endpoints and their reflections, and u_p=r_p+v_p(S). For F=sum f_i z^i put v(F,p)=min_i(v_p(f_i)+i u_p). At x=p^r X the coefficients of z are divisible by p^u. Thus the numerator has content at least V_p=sum t_i v(F_i,p). The extra moment cannot reduce this lower bound. In the Laurent expansion at zero the coefficient a_h of x^(−h), 1≤h≤n+1, satisfies

    v_p(a_h) ≥ V_p − r_p(n+1−h) − (n+1)v_p(S).

To see this directly, take the power series of N(p^r X(S−p^r X))/(S−p^r X)^(n+1) at X=0; after clearing the displayed factor S^(n+1) the denominator becomes (1−p^r X/S)^(n+1), an integral series at p. Reflection gives the same pole coefficients at S. When a term h≥2 is evaluated after integration, division by x_endpoint^(h−1) costs at most r_p(h−1). Consequently S product_p p^ceil(n f_p) clears every remaining endpoint or simple-pole denominator apart from the integration divisor h−1, where f_p=max(0,u_p−sum w_i v(F_i,p)). The same bound covers the logarithm coefficient. No primes outside P enter the pole coefficients: the Taylor denominators divide powers of S. Division of the original polynomials in x has unit leading denominator coefficient, so its polynomial part has integer coefficients. If D=deg N, the quotient term integrates denominators up to 2(D−n)+5 at j=3. A common multiplier is therefore

    C_n=S product_p p^ceil(n f_p) lcm(1,...,max(n,2(D−n)+5)).

No deletion of large primes is claimed or required by this certificate.

## Explicit all-index estimates

The secular polynomial is z sum_i w_i F'_i product_(j≠i)F_j − product_j F_j. It contains every nonzero stationary modulus of product |F_i(z)|^w_i/z. The outer endpoints give zero. The verifier counts every root in the physical interval via signed Sturm pseudo-remainders and isolates them in rational boxes of width ≤10^−30. The profile has only simple pairwise coprime factors. On [l,r] the bound |F(mid)|+(r−l)sum_i i|f_i|max(|l|,|r|)^(i−1) bounds |F|. Evaluation of log by a rational atanh series with explicit geometric tail yields an upper bound U for the logarithmic physical supremum. An upper bound G for the logarithmic coefficient rate is obtained at y. Let I,J be the O(1) logarithmic bounds printed/implemented in bls.py: for ceilings multiply each single supremum of max(1,|F_i|) to power 1 for the endpoints, 2 for auxiliaries. Every individual factor supremum is enclosed at both endpoints and all derivative roots by the same Sturm procedure. Physical constants include 2*total interval length/min(z) and the supremum of the three extra powers of S²−4z. Coefficient constants include 2 and |S²−4y|^3. Hence at all n the three absolute integrals are ≤exp(I+nU) and |A|≤exp(J+nG).

For W=2 sum_i s_i deg(F_i)+6, s_i=1 or 2 the rounding charges, the lcm cutoff is ≤n+W since the total nominal degree ≤3/2. The only prime estimate required is Broadbent–Kadiri–Lumley–Ng–Wilk, arXiv:2002.11068v2, Appendix A, Corollary 15.1, (A.30), printed p. 25. For log(11)<b≤19 log(10) and all x≥exp(b), |psi(x)/x−1|≤max(0.94 exp(−b/2), 1.93378·10^−8), using their Table 8 row b=19log(10). Set b=min(log x,19log 10). Below or at 11 use psi(11)=log(27720)<11. Completing the square gives psi(t)≤(1+delta)t+max(11,0.94²/(4delta)) for every delta≥1.93378·10^−8. Define
    c0=1+delta+sum f_p log p,
    d0=(1+delta)W+log S+sum_(f_p>0)log p+max(11,0.94²/(4delta)).

Then C_n≤exp(c0 n+d0). All the proof estimates are outward-rounded rationals, not estimates of n→∞ slopes.

For an integer linear form of height H=max(|u|,|v|,|w|)≥1 change the three prime logs into the above three logs; the sum of the absolute coefficients is ≤59H. Set b=−U−c0>0, a=G+c0>0 and choose n=1+floor((log H+I+d0+log(2·59))/b). This is positive for the profiles used. Each row gives a rational integer after multiplication by C_n and subtraction of the corresponding weighted integrals from A times the target form. By rank at least one such integer is nonzero. The absolute contribution of the integrals after clearing is strictly less than 1/2. For this row |C_n A form|>1/2 (and A≠0). Consequently mu=a/b and

    K=ceil((log 2+J+d0+a+mu(I+d0+log(2·59)))/log 2)

give |form|>2^(−K)H^(−mu). The directed rational implementation rounds K upward. Low-index audits expand the primitive via integration by parts at powers z^k, check *all four rational columns* after clearing, compute exact determinants, and separately integrate at n=1,2 using high-precision Gauss–Legendre nodes. Quadrature is a numerical cross-check. No exact theorem depends on it.

## Joined optimal homogeneous prefactor

Let theta=log_2(7), J=2^24. If k<0 or k≥3m the required |k log2−m log7|≥log(8/7) m^−nu follows immediately. For m≥2^J and 0≤k<3m, height H≤3m and log(8/7)<1, so exponent nu=mu+(K+2mu)/J suffices. At m=1 equality occurs only at k=3. For 2≤m≤2^2048 the integer fixed-point atanh enclosure and successive continued-fraction best approximations in cf.py prove |k−m theta|>1/(2m^(5/2)). In each remaining band 2^j≤m<2^u, a reduced P/Q satisfies Q>2^u, bitlength(Q)<6j and 2^(u+1)|Q theta−P|<1, checked by exact integer arithmetic at both endpoints of a directed log2 enclosure. The nonzero integer Qk−mP then implies |k−m theta|>1/(2Q)>m^(−6)/2. Since (log 2)/2>log(8/7) (square 8/7 and compare with 2), this proves the prefactor, strictly for every m≥2. The m=1 equality ensures the prefactor is maximal at the claimed power. The bridge reconstructs each witness directly, with GMP half-gcd used only to find candidates; directed MPFR endpoints and independent exact integer inequalities verify them.

A shorter-prefactor refinement replaces max(11,0.94²/(4delta)) by the offset certified by prime_envelope.cpp for delta=1/d, d=4000,5000,8000,10000,12500,16000,20000,24000. It enumerates all primes and higher prime powers through 2^29, observing each jump in psi. It upper-bounds log(p) by scaling to a dyadic mantissa, evaluating a 2^15-cell log table by outward integer-rounded atanh, and bounding the intra-cell increment by its tangent. All checks use unsigned 64-bit or signed 128-bit integers with explicit size bounds. For larger real t, 0.94/sqrt(t)≤1/24000, and (A.30) applies globally. The certified offsets are 394,566,824,1081,1513,2054,2812,3729 respectively.

For the optional sharpest exponent, use also Broadbent et al., printed p. 3: |psi(x)/x−1|≤4.60·10^−14 for all x≥exp(3000). For smaller x the previous corollary and the x≤11 estimate give psi(x)−x≤2^4330 (since 4330 log2>3000, the relative error is below one, and psi(11)<11). Thus c0 at delta=4.60·10^−14 is valid with 2^4330 in place of max(11,0.94²/(4delta)); this version has the smaller exponent and substantially larger prefactor penalty. No extrapolation from an unverified tabulated numerical threshold is used.
