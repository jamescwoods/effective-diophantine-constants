# A certified lower bound for the four-prime S=70 method

**Scope.** Fix total t-degree 3n/2, the four exact prime-content charges of the Round 11 profile, full least common multiple, physical maximum and negative-real-axis paired Cauchy bound. An arbitrary number of real-rooted integer auxiliary factors with any nonnegative rational weights is allowed. The lower-exponent obstruction below applies even when the Cauchy radius is reoptimized. It is a bound on this particular Diophantine certificate procedure.

The companion equilibrium note proves that the transformed polynomial Q(u) has degree 3n/2, integer coefficients and all its roots on [−1,1]. Its physical rate before the least common multiple is

    U = n⁻¹ log max |Q(x)|/(49+x)^{n/2},   −1≤x≤1.

For some v>0 the corresponding Cauchy rate is B = n⁻¹ log(|Q(−49−v)|/v^{n/2}). Work with any even n clearing all the weights. The rates are homogeneous in n. Define E_p(s;P) as the minimum of the coefficient valuations of P(−49+p^s X), at p=7,5,2,3. Write h_p=2,2,4,1. The additional inverse content requirement is

    E_p(h_p; Q) ≥ n h_p/2.                                               (1)

Indeed write Q(−49+y)=∑ c_j y^j. Then C N(t)=∑ c_j A^{n−D+j}(1225−t)^{D−j} has *integer* coefficients. Its coefficients also in the shifted basis are integers, proving v_p(c_j)+jh_p≥(D−n)h_p. The minimum over j proves (1). By concavity (minimum of affine functions) also E_p(s;Q)≥ns/2 for all 0≤s≤h_p. These requirements are essential for the improved floor.

**Resultant bound.** Let F be a primitive integer polynomial and R any nonzero integer polynomial relatively prime to it. For any integer h>0,

    v_p Res(F,R) ≥ E_p(h;F) E_p(h;R)/h.                                (2)

In refined form, put d_s=E_p(s;F)−E_p(s−1;F) for s=1,…,h, d_{h+1}=0 and κ_s=d_s−d_{s+1}≥0. Then

    v_p Res(F,R) ≥ ∑_{s=1}^h κ_s E_p(s;R).                             (3)

Here is a proof accounting for roots with nonintegral or fractional local valuation. Use the usual extension of v_p to the algebraic closure. For a primitive polynomial the Gauss valuation at scale zero is zero. For each root r set t_r=max(0,v_p(r+49)), allowing infinity. The Gauss valuation of a linear factor at scale s is min(s,v_p(r+49)); Gauss valuations add under products by reduction over the valuation ring. Subtract the value at s=0. This yields

    E_p(s;F) = ∑_{r root of F} min(s,t_r).

For primitive R with roots y, the resultant product and the scale-zero identities yield

    v_p Res(F,R)= ∑_{r,y}[v_p(r−y)−min(0,v_p(r))−min(0,v_p(y))].

Each bracket is nonnegative. If both roots are integral it is at least min(t_r,t_y). If one is nonintegral that minimum is zero. Therefore the sum is bounded below by ∫₀ʰ N_F(t)N_R(t)dt, where N_F(t) counts t_r≥t and likewise for R. The two counting functions are decreasing. On an interval their average product is at least the product of their averages: integrate (f(t)−f(s))(g(t)−g(s))≥0 over its square. On [0,h] this gives (2). On each unit interval it gives (3) by summation by parts. A nonprimitive R multiplies its primitive form by an integer of valuation c≥0, adding deg(F)c to the left and at most deg(F)c to either right side (∑κ_s=d_1≤deg F and E_p(h;F)≤h deg F). This proves both versions including constant R.

**Finite dual.** The witness lists monic or nonmonic primitive irreducibles F_i with positive leading coefficient l_i, all roots in [−1,1], and rational coefficients λ_i≥0. Write Q=(∏F_i^{a_i n})R, dividing off every multiplicity. Let L=(log|lc R|)/n≥0 and let ν be the counting measure of the roots of R divided by n. Thus ν([−1,1])+∑a_i deg F_i=3/2. For each i the nonzero integer resultant gives the exact identity

    n⁻¹ log|Res(F_i,R)| = (deg F_i)L + ∫log|F_i(r)| dν(r).

Use the finite dual when μ is fixed. Require ∑λ_i deg F_i≤1+μ. For the single-scale form take 0≤η_p≤∑λ_i E_p(h_p;F_i)/h_p. Then (1),(2), additivity of E_p and the integer resultant imply

    ∑ λ_i n⁻¹ log|Res(F_i,R)|
       ≥ ∑ η_p log p [h_p/2−∑ a_i E_p(h_p;F_i)].                       (4)

In fact the left is ≥∑ η_p log p E_p(h_p;R)/n since each E_p≥0. The refined form permits 0≤η_{p,s}≤∑λ_iκ_{i,s} and replaces p,h_p by p,s in (4). The verifier supports both forms, identifying them by the number of η coefficients.

For a test probability σ on [−1,1], use its potential Uσ. Put c(r)=(2/3)log((49+r)/48). A direct minimization in v gives

    log(49+v+r)−(1/3)log v ≥ log(3·2^(−2/3))+(2/3)log(49+r).

Consequently the product over 3n/2 roots gives B≥n⁻¹log|lc Q|+log(72√3)+∫c(r)dν_total(r). Also U≥n⁻¹log|lc Q|+∫Uσ dν_total−(1/2)∫log(49+x)dσ. Here ν_total is the full normalized root measure including the F_i. Choose β satisfying, everywhere on [−1,1],

    β ≤ μ Uσ(r)+c(r)−∑λ_i log|F_i(r)|.                                 (5)

For each explicit F_i additionally require

    deg(F_i)β ≤ (1+μ)log l_i + ∑_{r root F_i}[μUσ(r)+c(r)]
                    −∑_{p,s} η_{p,s} E_p(s;F_i) log p.                 (6)

The single-scale sum uses only s=h_p. Substitute (4) into (1+μ)L≥∑ λ_i deg(F_i)L; use (5) on ν and (6) on all separated factors. Collecting the mass 3/2 gives

    1+B+μ(1+U) ≥ 1+μ+log(72√3)−(μ/2)∫log(49+x)dσ
                        +(3/2)β + (1/2)∑η_{p,s} s log p.               (7)

This lower bound is uniform in the integer auxiliary factors, their weights, R and its degree. It even allows an arbitrary v>0. If (7) is positive the exponent (1+B)/(−1−U) exceeds μ whenever the denominator is positive.

**Machine certificate.** Each atom in floor_witness.json represents a normalized *arcsine distribution on a closed interval*, so its logarithmic potential is finite everywhere. For an interval of center C and half-width d the potential equals log[(v+√(v²−d²))/2] with v=max(d,|r−C|). This follows from the boundary and exterior arcsine formulas in the equilibrium note. Throughout any test bin, using its smallest distance from C gives a rigorous lower bound. For each irreducible F_i, isolate its roots in rational intervals. On each test bin, summing logs of the maximum distances to these root intervals bounds log|F_i| above. The code takes the minimum over all bins of these downward bounds in (5), checking (6) separately on the isolated roots. No point sampling or unverified LP optimum enters (7).

arithmetic_floor12.py checks the prime-content, integer resultants, mass, and dual constraints with rational/isqrt inequalities. SymPy is used for exact factor irreducibility and root isolation. The interval logarithm uses 20 terms of the arctanh series after dyadic reduction and directed fixed-point rounding; its explicit positive tail is less than 2⁻⁵². The certificate file records the full rational dual. The optimization that produced the rational witness is unnecessary for checking the proof. See arithmetic_floor12.out for the certified exponent and margin.

**Converse algebraic characterization.** In fact the inverse Gauss constraints in (1) are sufficient for arithmetic realizability of the normalized *profile*. Given a primitive integer Q of degree D=3n/2 with all roots in [−1,1], define N(t)=A^{n−D}(1225−t)^D Q(A/(1225−t)−49). Its coefficients in powers of 1225−t are precisely c_j A^{n−D+j} in reverse order, for c_j=[y^j]Q(−49+y). Thus N is an integer polynomial if and only if (1) holds at all four primes. At any prime p outside A the transform is invertible over the p-adic integers on degree-D homogeneous polynomials (its two-variable matrix has determinant a p-adic unit), so N remains primitive locally. At p|A write A=p^h u where u is a local unit. Then

    p^(−hn) N(1225+p^h Y) = u^{n−D} (−Y)^D Q(−u/Y−49).

The coefficient Gauss valuation of the right-hand side is zero: translation by −49, inversion and scaling by units preserve the local coefficient content of a primitive Q. Hence E_p(h;N centered at 1225)=hn. Divide N by its integer coefficient content C to make it primitive. Every prime of C divides A, and the required four-prime normalizer of N/C is now exactly C. Therefore the original integral construction recovers Q. Its physical and single-circle majorants are the exact transformed sizes stated above. The degree of N is D since the leading t coefficient is proportional to Q(−49)≠0. This equivalence concerns profile arithmetic and leaves the sign/orientation and comparison of the two interval lower bounds as separate conditions for a Diophantine proof.
