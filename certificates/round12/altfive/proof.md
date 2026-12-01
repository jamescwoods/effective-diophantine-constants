# An obstruction for Laurent integrals on pure (2,5)-smooth endpoint triples

Let 0<a<b<c be positive integers, L=lcm(a,b,c), and n≥1. Let P be a nonzero real polynomial of degree d with leading coefficient of absolute value at least one and constant coefficient of absolute value at least L^n. These two fundamental bounds hold in particular after termwise endpoint normalization of an integer Laurent primitive, whenever c_d is a nonzero integer and c_0 is a nonzero multiple of L^n. Reindex the numerator first to cancel any powers of x at zero. Put T=max_{[a,c]} |P(x)|/x^n, A=(c−a)/4, H=(√a+√c)^2/4, t=L/(ac). Then

    log T ≥ max{ d log A − n log H,   d log(tA) − (d−n) log(tH) }.  (1)

The proof includes d<n and has no upper degree assumption. For the arcsine measure defined by x=(a+c)/2+2A cos θ with θ uniform on [0,2π], each linear factor x−z has mean log modulus at least log A. Indeed x−z=A e^{-iθ}(e^{iθ}−u)(e^{iθ}−v), uv=1. The integral of log|e^{iθ}−u| is log max(1,|u|), by the convergent logarithm series on the open unit disk, scaling for |u|>1, and passage to the unit circle (the integrable local singularity is log|sin(θ/2)|). Applying the same identity at z=0 gives mean log x = log H. Factor P over C and integrate its log modulus minus n log x. This proves the first term in (1). Under y=L/x one has P(x)/x^n=Q(y)/y^{d−n}, where Q(y)=L^{-n}y^dP(L/y) has leading coefficient P(0)/L^n. The endpoints become L/c,L/a; their A,H are tA,tH. Apply the first argument to Q. This gives the other term.

A rational split of the slope d/n yields the following exact bounds. For ratios below the split use the second decreasing line in (1). For ratios above it use the first increasing line. The split points and lower bounds are rounded in opposite directions by laurent_obstruction.py.

| triple | split | log(T)/n greater than | cleared log peak / n greater than for n≥2^20 |
| --- | ---: | ---: | ---: |
| 25,32,40 | 1.936 | −.911 | .010 |
| 125,128,160 | 1.955 | −.717 | .204 |
| 100,125,128 | 2.047 | −.751 | .170 |
| 16,25,32 | 2.142 | −.182 | .739 |

For the last column it suffices to multiply by lcm(1,…,n), as in the full-lcm versions which use s≥n. A self-contained lower bound for its logarithm ψ(n) follows by taking f(t)=⌊t⌋−⌊t/2⌋−⌊t/3⌋−⌊t/5⌋+⌊t/30⌋. This function has period 30 and its values on 0,…,29 are in {0,1}, by checking the 30 integers. Thus the prime-power expansion of log n! gives ψ(n)≥log n!−log ⌊n/2⌋!−log ⌊n/3⌋!−log ⌊n/5⌋!+log ⌊n/30⌋!. Integral comparison for the monotone logarithm gives |log ⌊y⌋! −(y log y−y)|≤2+log(1+y) (also ≤2+log y for y≥1, by integrating log t between 1 and ⌊y⌋ and between 1 and ⌊y⌋+1). On substitution ψ(n)≥n(log 2/2+log 3/3+log 5/5−log 30/30)−5(2+log n). The coefficient exceeds .92129 and the error divided by n decreases beyond 2^20, giving ψ(n)>.921n there.

For sign-constant integrands on each of [a,b], [b,c], this failure is visible in the actual cleared integral. At a maximizing point x₀ choose its containing branch and a one-sided interval J of length 1/n in that branch with endpoint x₀ (for sufficiently large n). On J, |P|≤T x₀^n exp(1/a). After affine rescaling to [−1,1], the polynomial's Chebyshev coefficients have modulus ≤2 sup_J |P| by cosine orthogonality. Since |T_j'|≤j² (use |sin(jθ)|≤j |sin θ|), this gives sup_J |P'|≤4n(d+1)^3 T x₀^n exp(1/a). Therefore throughout the first 1/[8n(d+1)^3 exp(1/a)] units from x₀, |P(x)|≥T x₀^n/2. The denominator x^{n+1}≤c x₀^n exp(1/a). One branch has absolute integral at least T/[16 c n(d+1)^3 exp(2/a)]. Thus in any family with d polynomial in n the larger full-lcm normalized absolute integral grows exponentially. Relative sign between integrals and possible cancellation between them matter when using a different analytic proof. The result concerns the usual coefficient normalization, full-lcm clearing and branchwise absolute estimates; it permits a saving from a new joint divisibility or cancellation argument.

The independent computational example takes P=((x−a)(x−b)(x−c))^{2n} at n=1,3,5. The compact polynomial 2n x [(x−a)(x−b)(x−c)]′ −(n+1) [(x−a)(x−b)(x−c)] contains all nonzero extrema of the actual integrand. The Sturm chains certify exactly one in each open component. Exact Fraction integrals verify integer rational parts with lcm up through 5n. Eight independent 155-digit computations at n=1 agree to relative error <10^(−105).

## Literature cross-check

Luchin–Salikhov–Zolotukhina, Chebyshevskii Sbornik 20(4) (2019), pp. 226–235, eq. (1), Theorem 1, give 14.5640221 for their four-number form for sufficiently large height. Setting the ln 3 coefficient to zero gives a published bound for the pure (1, ln 2, ln 5) form; setting the ln 2 and ln 3 coefficients both to zero gives µ(ln 5)≤15.5640221. This is a verified comparator, and the search did not establish global priority for either specialization. The 5.119417 bound discussed in their introduction is for ln(5/3). Bouchelaghem, He, Li and Wu, J. Korean Math. Soc. 61(2) (2024), 293–307, give 9.197 for the linear span of 1, ln(3/4), ln(5/4), whose logarithmic coefficient vectors do not span ln 2 and ln 5 (cancellation of ln 3 forces the first vector's coefficient to vanish). Their 9.197 cannot simply be carried over by a rational change of basis.

Primary links: https://www.mathnet.ru/eng/cheb846 and https://doi.org/10.4134/JKMS.j230133 .

## Classification across all positive (2,5)-smooth endpoint triples

Assume gcd(a,b,c)=1; the two consecutive endpoint ratios have independent logarithms; s=max(n,d−n)≥2^20. Consider the full primitive normalization used above, with clearing factor lcm(1,…,s). Apart from the four oriented triples

    (2,4,5), (4,5,10);   (4,5,8), (5,8,10),

the normalized peak is >exp(.007 s) for every d, independently of the auxiliary factors. The first two and last two are reciprocal pairs. Indeed L divided by the endpoints reverses their order; its three resulting endpoints have gcd one and their lcm is again L, prime by prime. In that orientation the extreme coefficients of Q are c_0/L^n and c_d L^(d−n). Thus in either orientation the same two extreme-coefficient inequalities hold. One orientation has exponent s≥0 and 0≤d/s≤2. This proof concerns primitive scales and its standard termwise/full-lcm normalization.

If both the triple and its reciprocal have square-root gap √c−√a>1.3, then A>1. For d≥2n the first expression in (1) is ≥n log(A²/H). For d≤2n the decreasing second expression is ≥n log(tA²/H). Both A²/H=(√c−√a)²/4 and t A²/H (the same expression on reciprocal endpoints) exceed 169/400. Consequently log T>−.914 s. This argument can equivalently be run in the orientation with exponent s. The full lcm gives the conclusion from ψ(s)>.921s.

For the exceptional computation, consider any primitive smooth triple with square-root gap ≤1.3. If a=1 then c≤5. Otherwise the triple contains a pure power of 2 and a pure power 5^v of 5, with v≥1, by taking an odd element and an element prime to 5. The banked Round 11 homogeneous lower bound gives

    (1/5)v^(−14.655) < |u log 2−v log 5| ≤ log(c/a) ≤ 2.6/√a.

Hence 5^(v/2)≤√c≤√a+1.3 < 13 v^15+1.3. This fails at v=100 and at every larger v: 5^50>13·100^15+2 and √5 (100/101)^15>1, which lower bounds the growth ratio of 5^(v/2)/v^15 beyond 100. Therefore c≤(5^(99/2)+1.3)^2 <2·5^100. The script lists all smooth integers below this bound, enumerates all triples of sufficiently close endpoints, and tests the gcd. Exactly nine primitive triples survive. Add their reciprocals, and remove the rank-one rows (1,2,4) and (16,20,25). For each remaining orientation evaluate (1)/s on t=d/s∈[0,2]; each of 2,000 rational subintervals has an outward-rounded lower bound using both affine functions. All triples except the four displayed exceed −.914 uniformly in both orientations. The interval factors, gcd and shape tests use only integer arithmetic and positive rational series tails. The two exceptional reciprocal classes are open for other choices of the numerator. This is a classification of a *necessary* condition for this particular method, and does not assert the method succeeds on those classes.

Standard ratios with repeated or commensurable logarithms are omitted since they cannot represent the target pair. In particular [16,20,25] has equal consecutive ratios. The four named triples have unimodular independent log coordinates. The polynomial degree is automatically ≤2s, so the actual-integral obstruction follows from the same local Chebyshev derivative estimate with s replacing n.

### Lower bounds on the exponent that remains possible

For all roots positive and 1≤d/s≤2 (choose the orientation with exponent s, and assume a logarithmic coefficient exists), put h=d/s. By AM–GM on the binom(d,s) monomials in the elementary symmetric polynomial, |c_s|≥binom(d,s) L^{s(d−s)/d}, since the extreme coefficients have moduli at least 1,L^s. If d=s this reads |c_s|≥1. Because s is a mode of the binomial distribution with parameters d, s/d, the binomial coefficient is at least exp(s[h log h−(h−1)log(h−1)])/(d+1). Thus

    log |c_s|/s ≥ h log h−(h−1)log(h−1)+(1−1/h)log L−.00002.

Here log(2s+1)/s<.00002 for s≥2^20 by monotonicity. The right-hand main term increases for 1≤h≤2. In the notation of (1) write f(h)=max(h log A−log H,h log(A/H)+log(tH)). For any ν the standard full-lcm coefficient-versus-peak numerator is bounded below by

    {log(|c_s| e^{ψ(s)}) + ν log(T e^{ψ(s)})}/s
    ≥ (1+ν)·.921 + h log h − (h−1)log(h−1) + (1−1/h)log L + ν f(h) − .00002.

A strictly positive minimum precludes a slope ratio ≤ν in the usual coefficient-growth versus error-decay estimate. For the pair {(2,4,5),(4,5,10)} this is positive at ν=10.1, with worst certified margin .01399. For {(4,5,8),(5,8,10)} it is positive at ν=6.14 with worst margin .0065. Each lower estimate uses 1,000 rational intervals on [1,2], monotonicity of the binomial term, both affine functions, and exact rational logarithm bounds. If an integral is bounded branchwise rather than by the peak, the polynomial loss proved above vanishes on division by s, leaving these same strict asymptotic restrictions. This last statement concerns the coefficient-growth vs branchwise-decay method, which compares log |Q| with −log(error). Arbitrary other uses of the normalized integrals are outside its scope.

### Certified finite-factor search on the surviving triples

At each surviving triple allow every primitive irreducible real-rooted positive-leading linear/quadratic integer factor supported on the closed interval, through leading coefficient 12,8,10,10 for (2,4,5), (4,5,10), (4,5,8), (5,8,10), respectively. Let w_i denote the multiplicities divided by n, d_i the factor degrees, c_{p,v,i}=min_j(v_p([X^j]P_i)+vj). Put S=max(1,Σd_iw_i−1); then s=nS. After minimal termwise endpoint normalization the contribution of an endpoint prime p to the logarithmic scaling per n is D_p log p, with D_p=max(0,max_v[v−Σw_i c_{p,v,i}]), v running through endpoint valuations. This follows by substituting X=p^vY, extracting the content there and using multiplicativity of the minimum coefficient valuation (reduce primitive polynomials modulo p). Because the triple is primitive and the factors are primitive, valuation zero is always represented and no negative correction is available.

Here is a finite lower certificate at all weights. Take f=.984 and assign masses λ_t≥0 summing to 1 to rational sample coordinates. Introduce α∈[0,f] and prices τ_{p,v}≥0 with Σ_v τ_{p,v}≤log p. Then

    f S + log(T)/n ≥ C + Σ_i w_i G_i,
    C=f−2α+Στ_{p,v}v−Σ_t λ_t log t,
    G_i=α d_i+Σ_t λ_t log|P_i(t)|−Στ_{p,v} c_{p,v,i}.

This follows from fS≥f−2α+αΣ_i d_iw_i and from Jensen's elementary lower bound of a maximum by an average of log values. All prices in duals.json are rational with denominator 10^10. Every G_i is nonnegative by integer fixed-point atanh enclosures. The minimum C across the four triples exceeds .01093. The enumeration in finite_basis.py includes exactly 1,990, 5,281, 2,817 and 5,651 factors; for quadratics it requires a positive nonsquare discriminant, both endpoints on the exterior, and the vertex inside. Since ψ(s)>.921s and the termwise-cleared residue is a nonzero integer, the standard coefficient/branch-error ratio cannot asymptotically improve on .921/(.984−.921)=14.6190476… on any of these four catalogues. The integral versus peak loss is O(log s) as proved above. This certificate holds for simultaneous arbitrary weights on the entire catalogue. The unrestricted higher-degree problem on these four triples stays open.
