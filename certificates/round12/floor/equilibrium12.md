# The two continuous minimax problems on the Round 11 degree slice

Use natural logarithms. Fix the pole power per unit scale at 1 and the degree in t per unit scale at d=3/2, as in the inherited S=70 certificate. The physical interval is E=[0,b], b=49, the external pole is c=1225 and the weighted log profile is Uν(x)−log(c−x), where Uν(x)=∫log|x−r|dν(r), ν(E)=d. Divide ν by d for the root probability measure. For a positive Cauchy radius R write T=(35+R)^2, so T−c=R(70+R). Define

    Aν=max_E [Uν(x)−log(c−x)],  Bν(T)=Uν(T)−log(T−c).

The Cauchy numerator estimate used in this construction evaluates the roots on the negative real axis at −R and pairs them with denominator factors. It is valid, in particular, for R²<70·28. The complete lcm through n+O(1) has asymptotic log cost n per scale n. Taking the asymptotic cost as exactly 1 gives the optimistic comparison engine. A prime/leading coefficient cost F adds to both rates. Provided its denominator is positive, the estimated exponent is

    Q(ν,R,F)=[1+Bν(T)+F]/[−1−Aν−F].                           (1)

At an optimum of the relaxations below the physical profile is constant on E, so the two interval maxima are equal. For a discrete witness unequal interval maxima can increase its exponent. There is no statement here about changing the degree budget, integrand dimension, or arithmetic normalization.

**Theorem.** If F=0 (monic real-root relaxation), the exact infimum of (1) is in (2.35835954,2.35835956). If F≥max(0,log 58800−Uν(c)), the exact infimum is in (2.94445757,2.94445759). Both use the same explicit measure and radius. The second constraint is necessary in the Round 11 primitive-integer-factor normalization with all four endpoint contents. The second value is therefore a certified lower bound on the floor of that full arithmetic construction. It need not be attained by integer factors.

**Potentials.** Write κ=b/4; let τ be the arcsine probability on E, the image of uniform angle under x=2κ(1+cos θ). For v>b put

    w_v=(2v−b+2√(v(v−b)))/b >1.

Let ω_v be the image of the Poisson kernel of parameter 1/w_v on the circle, which has density √(v(v−b))/(v−x) relative to τ. The constant Fourier coefficient of log(v−x) is log(κ w_v), and its jth cosine coefficient is −2w_v^(−j)/j, since v−x=κ w_v|1−e^{iθ}/w_v|². Integrating these absolutely convergent series, and taking the limit at a point of E from outside the circle, gives

    Uτ(x)=log κ, Uω_v(x)=log(v−x)−log w_v                       (x∈E),
    Uτ(T)=log(κ w_T),  Uω_v(T)=log(κ w_T)+2log(1−1/(w_v w_T)) (T>b).

For the boundary limit, factor |x(θ)−x(φ)|=κ|e^{iθ}−e^{iφ}||e^{iθ}−e^{−iφ}|. The kernels log|1−r e^{it}| converge to log|1−e^{it}| in L¹ as r↑1: for 1/2≤r≤1 use |1−r e^{it}|²=(1−r)²+4r sin²(t/2), so a constant plus |log|sin(t/2)|| is an integrable majorant. Multiplication by the bounded Poisson density preserves the convergence. The displayed formulas thus hold also at both endpoints.

Set ν*=ω_c+τ/2. Its physical log profile is constant A*=(1/2)log κ−log w_c. Also Uν*(T)=(3/2)log(κ w_T)+2log(1−1/(w_c w_T)).

**Duality without a discretization.** For the zero-fee case take a trial exponent μ equal to the candidate at ν* and its optimal R determined below. Define σ=(1+1/μ)τ−ω_T/μ. This is a probability, positive since μ>2 and dω_T/dτ≤√(c/(c−b))<1.1. The potential μUσ(r)+log(T−r) is constant on E. Replace max in Aν by integration of its argument against σ. For every ν of the specified mass this gives

    Bν(T)+μ Aν ≥ Bν*(T)+μ A*.

Indeed the resulting linear functional of ν is the integral of a constant and replacing the max by the integral is equality for ν*. Interchanging integrations is legitimate for arbitrary finite ν since the negative logarithmic singularity at each r has uniformly bounded integral against σ by the potential formulas and log⁺≤log b. Hence 1+Bν+μ(1+Aν)≥0 whenever it holds for the candidate. This proves optimality.

For the second relaxation let W=log 58800. Use σ=((μ+1)ω_c−ω_T)/μ. This is a probability with positive density since dω_c/dτ≥√((c−b)/c)>.97, dω_T/dτ<1.1 and μ>2. The potential μUσ(r)+log(T−r)−(μ+1)log(c−r) is constant on E. The same integration shows that Bν+μAν+(μ+1)(W−Uν(c)) is minimized at ν*. The actual allowable F satisfies F≥W−Uν(c), with equality feasible at ν* in this relaxed model since there W−Uν*(c)>0. This proves the second minimum.

**Exact radius and values.** Write D=35+√1176, L=49/D and Z=35+R+√((35+R)²−49). Algebraic substitution into the potential formula gives

    exp Bν*(T)=(Z/2)(Z²−L²)/(Z²−D²),   exp A*=343/(2D²).

Z ranges over (D,∞) as R ranges over (0,∞). The sign of the Z derivative of exp Bν*(T) equals the sign of Z⁴+(L²−3D²)Z²+L²D². This polynomial is negative at D and positive for sufficiently large Z. As a quadratic in Z² its smaller root is in (0,D²) and its larger root is the unique minimizer on Z>D. Therefore

    Z²=(3D²−L²+√((3D²−L²)²−4·2401))/2,
    R=(Z+49/Z)/2−35 ∈ (25.21212,25.21213).

This is inside the admissible Cauchy range. The nonzero fee is W−(3/2)log(D²/4)−2log(1−L²/D²). The signs and intervals in the theorem follow by exact rational square-root and logarithm enclosures in equilibrium12.py. No numerical extremum search is used.

**The arithmetic constraint and why root density does not determine the exact floor.** For an integer factor P with all roots in E let v_p be the minimum coefficient valuation of P((p^{r_p}X−35)²) at p=2,3,5,7 with r=(3,1,1,1). Evaluating at X=0 gives ∏p^{v_p}≤|P(1225)|, because all the indicated prime powers divide the same nonzero integer. Add the log bounds with the weights used in the product. If C=∑log p max(0,u_p−∑w_P v_{p,P}) and λ=∑w_P log|lc(P)|, the effective cost F=C+λ satisfies

    F ≥ ∑u_p log p−Uν(1225)=log 58800−Uν(1225),

where u=(4,1,2,2). C and λ are nonnegative. This derivation also explains why dropping the costs entirely is a relaxation.

For n≥1 take the monic integer P_n(t)=2·2ⁿ T_n((t−25)/4), T_n the Chebyshev polynomial. Equivalently P_0=2, P_1=t−25 and P_n=(t−25)P_{n−1}−4P_{n−2}. All roots of P_n and P_n−1 (subtract 1 from its value) are real and simple in [21,29], with the same limiting arcsine root measure and the same monic leading coefficients. Indeed each cosine monotonicity interval [jπ/n,(j+1)π/n] contains exactly one solution of cos(nθ)=0 and one of cos(nθ)=2^{−n−1}; this also proves weak convergence by Riemann sums. Yet after t=(8X−35)², t−25 is an integer polynomial divisible coefficientwise by 2. The recurrence shows inductively that 2ⁿ divides P_n coefficientwise, whereas P_n−1 has odd constant coefficient. The normalized 2-adic content gap is at least 1 in every degree. Weak archimedean root convergence alone cannot enforce the requested prime-by-prime constraints; additional arithmetic coordinates or an integer-polynomial extremal argument are essential.

## An arithmetic obstruction from the integer Chebyshev problem

Put A=58800, Z=A/(1225−t) and u=Z−49. This sends t=0,25,49 exactly to u=−1,0,1. For each p=2,3,5,7 set r=(3,1,1,1), u_p=(4,1,2,2). The valuation of the coefficient content of N((p^rX−35)²) equals that of N(1225+p^{u_p}Y): after setting Y=(−70p^rX+p^{2r}X²)/p^{u_p}, the reduction of Y modulo p is nonconstant. Substitution by a nonconstant polynomial is injective over the residue field. Dividing the transformed polynomial first by its p-power content thus preserves nonzero reduction. Writing N(1225+y)=∑b_j y^j gives the exact formula v_p=min_j(v_p(b_j)+u_p j). This is multiplicative under products by the same reduction argument.

Take n even with all rational factor exponents nw_i integral, D=3n/2 and N their degree-D integer product. Let C be precisely the product of four endpoint normalizers, ∏ p^max(0,u_p n−v_p). Then

    Q(u)=(49+u)^D A^(−n) C N(1225−A/(49+u)) ∈ Z[u].

Indeed the coefficients C b_j A^{j−n} are integers, by the content formula (and integrality outside these four primes). The degree is exactly D since N(1225)≠0. All D roots lie in [−1,1]. The prime-cleared physical profile is exactly |Q(u)|/(49+u)^{n/2}. The analogous Cauchy numerator majorant at t=(35+R)²>1225 is |Q(−49−v)|/v^{n/2}, where v=A/(t−1225)>0. These equalities hold before the lcm. Taking any multiple of the common weight denominator leaves their nth roots fixed.

For any nonzero integer Q of degree D, Q(u)Q(−u)=P(u²) for an integer polynomial P of degree D. On [0,1], ||P||≤||Q||². The definition of t_Z as the infimum of the normalized norms (equivalently, apply the definition to successive powers of P) implies ||P||≥t_Z([0,1])^D. I. Pritsker's Theorem 3.1, *Small polynomials with integer coefficients*, Journal d'Analyse Mathématique 96 (2005), 151–190, gives 0.4213<t_Z([0,1])<0.4232, so the normalized physical sup is at least .4213^{3/4}/√50. Source: https://math.okstate.edu/people/igor/intcheb.pdf , Theorem 3.1.

Since Q has D real roots in [−1,1] and nonzero integer leading coefficient, its Cauchy numerator majorant is at least (48+v)^{3n/2}/v^{n/2}. Minimizing its nth root over v>0 gives 72√3 at v=24, by a single differentiation. Adding the full lcm growth rate 1 in natural logs proves the following rigorous floor for the specified S=70 majorants, allowing every admissible rationally weighted integral factor set at degree 3/2 and every paired Cauchy radius:

    exponent ≥ [1+log(72√3)]/[−1+(log 50)/2−(3/4)log(.4213)] > 3.63142987.

The conclusion concerns certificates based on these particular profile and circle majorants and this normalization. It does not assert a lower bound for actual logarithmic forms, or for a different estimate of the true Cauchy coefficient. Both the integral transformation and this exponent are checked by equilibrium12.py. This stronger arithmetic lower bound still leaves a substantial gap to the best certified upper bound. The integer Chebyshev obstruction also shows explicitly what a continuous root-density optimization misses.
