# The exact simultaneous derivative test

Fix a prime \(p>d\) and \(d\) distinct elements \(c_1,\ldots,c_d\) of \(\mathbb F_p\). Give each a multiplicity \(0\le r_i<p\), possibly zero. Put \(H(X)=\prod_i(X-c_i)^{r_i}\).

**Theorem.** All \(d-1\) rational differentials
\[
 X^j H(X)\,dX,\qquad 0\le j\le d-2,
\]
have rational primitives in characteristic \(p\) precisely when \(\sum r_i\le p-d\). For fixed distinct nodes this happens for exactly \(\binom p d\) multiplicity vectors, by stars and bars.

**Proof.** Put \(U=X^p\) and \(F=\mathbb F_p(U)\). The polynomial \(Y^p-U\) is irreducible over \(F\), by Eisenstein at \(U\). Hence \(1,X,\ldots,X^{p-1}\) form an \(F\)-basis. The derivative annihilates \(F\) and maps this basis onto the span of \(1,X,\ldots,X^{p-2}\). In particular a rational function has a rational primitive exactly when its coefficient on \(X^{p-1}\) vanishes in this basis. Represent \(H(X)\) by \(h(X)\) for the unique \(h\in F[Y]\) of degree \(<p\). For \(0\le j\le d-2\), terms of \(Y^j h\) of degree \(\ge p\) reduce using \(X^p=U\) to degrees below \(p-1\). Thus exactness of all the moments gives \(h_{p-1}=\cdots=h_{p-d+1}=0\) and \(\deg h\le p-d\).

Now put \(P(Y)=\prod(Y-c_i)\), \(S(Y)=\sum_i r_iP(Y)/(Y-c_i)\). The polynomial identity \(PH'=SH\), evaluated at \(X\), yields \((Ph'-Sh)(X)=0\) because the coefficients of \(h\) have derivative zero. The degree of this last polynomial over \(F\) is at most \(d+(p-d)-1=p-1\). Irreducibility therefore gives \(Ph'=Sh\) in \(F[Y]\). At each \(c_i\), divide by \(Ph\) and compare the coefficients of \((Y-c_i)^{-1}\). The one on the left is the order of \(h\) there modulo \(p\), and the one on the right is \(r_i\bmod p\). As \(\deg h<p\), these orders are exactly \(r_i\). In particular
\[
 \sum_i r_i\le\deg h\le p-d .
\]
Conversely, under that bound every \(Y^jH(Y)\) has degree at most \(p-2\), so each monomial has a polynomial primitive. The proof also applies to a perfect field of characteristic \(p\) containing the nodes. It applies over a splitting field to auxiliary irreducible factors. Primitivity descends since the missing \(X^{p-1}\)-coefficient can be checked in the original field. When more nodes are inserted with the moment count fixed, the degree estimate forcing \(Ph'-Sh=0\) is lost.

## Reflected profile

Write \(v=x-35,\ t=v^2,\ N=Bn,\ T=a+b_1+b_2+\sum d_i e_i\), including auxiliary integer polynomials \(P_i\) of degrees \(d_i\) with multiplicities \(e_i n\). In characteristic \(p>7\), use
\[
 dv=t^{(p-1)/2}dt/(2v^p).
\]
Extract all \(p\)-th powers from the factor at 0, all other numerator factors, and the denominator. Up to a nonzero \(p\)-th power and a nonzero scalar, the common differential is
\[
 H(t)\,dt=t^\gamma(t-25)^{b_1n\bmod p}(t-49)^{b_2n\bmod p}
 (1225-t)^{p-1-(N\bmod p)}\prod_iP_i(t)^{e_i n\bmod p}\,dt,
 \quad \gamma=(an+(p-1)/2)\bmod p.
\]
A nonzero \(p\)-th power preserves and reflects exactness. Passing from \(\mathbb F_p(t)\) to \(\mathbb F_p(v)\) also preserves and reflects it. Indeed, averaging an upstairs primitive with its transform under \(v\mapsto-v\) gives one downstairs since the differential is invariant and 2 is a unit. Without auxiliary polynomials the four nodes are distinct at every \(p>7\). Their six positive differences are \(25,49,1225,24,1200,1176\), all with prime factors at most 7. Thus simultaneous exactness for \(j=0,1,2\) is equivalent to \(\deg H\le p-4\).

For \(s=Bn/p\), put \(E(s)=\{as/B-1/2\}+\{b_1s/B\}+\{b_2s/B\}+\sum d_i\{e_i s/B\}-\{s\}\). Since \(p\{an/p-1/2\}=\gamma+1/2\),
\[
 2\deg H=2pE(s)+2p-3
\]
when optional factors keep their degrees modulo \(p\). Degree drops only help. Thus \(2pE(s)<-3\) is sufficient with optional factors and necessary for simultaneous exactness without them. The odd integer \(2pE(s)\) is congruent to \(2(T-B)n\bmod p\). Hence \(E(s)<0\) suffices upon discarding prime divisors of \((2(T-B)n+1)(2(T-B)n+3)\).

If \(p^v\) occurs in the lcm, one factor of \(p\) can be deleted. Exactness forces all coefficients with index \(lp-1\) to vanish in the Laurent expansions at both poles and at infinity. Thus every primitive term whose denominator index is a multiple of \(p\) has a numerator divisible by at least one \(p\). Multiplication by \(p^{v-1}\) clears these terms. Rational endpoint cancellations can permit extra deletions even when a differential fails to be exact.

## Four-endpoint profile

For \(p>5\) the nodes \(0,36,40,45,48\) are distinct since all pairwise differences have prime divisors at most 5. After stripping common \(p\)-th powers, use \(r_0=p-1-(Bn\bmod p)\) and \(r_i=w_i n\bmod p,\ 1\le i\le4\). The theorem with \(d=5\) shows all four moments are exact precisely when
\[
 (Bn\bmod p)-\sum_{i=1}^4(w_i n\bmod p)\ge4.
\]
With auxiliary factors the corresponding degree bound remains sufficient. Without them the equivalence rules out any further savings obtained solely by locating extra vanishing coefficients that make all four integrands rational derivatives.

**Sharpness controls.** At the actual reflected nodes modulo 11, multiplicities \((1,1,5,4)\) give exact first two moments although their sum is 11. The third moment fails. At the actual unreflected nodes modulo 11, multiplicities \((1,6,2,4,2)\) give exact first three and fail the fourth. The verifier also tests actual rational denominators. For \((a,b_1,b_2;B)=(3,1,2;4),\ n=2,\ p=11\), the condition \(E<0\) alone incorrectly includes the prime. Here \(2pE=-3\). The third moment's rational part on \([35,40]\) is \(-1155138547772822027596245875/45416448\) in lowest terms, so removing 11 fails. For \((12,14,13;25),n=14,p=13\), the cutoff of 395 includes \(13^2\). The improved normalizer divides out 13, and the actual denominator still needs the remaining factor of 13.

## Reflected clearing and rank

Take \(r=(3,1,1,1)\) at \(p=2,3,5,7\), respectively, bounding all endpoint valuations for \(35,40,42,35,30,28\). After substituting \(x=p^rX\), the content valuations of \(t,t-25,t-49\), read by row, are
\[
 (0,0,2,2),\quad(4,1,2,0),\quad(3,1,0,2).
\]
Indeed \(t-z=p^{2r}X^2-70p^rX+1225-z\), so take the minimum of its three coefficient valuations. For \(P_i\), take the content of \(P_i((p^rX-35)^2)\). Their valuations add exactly by reduction of primitive polynomials modulo \(p\). Write \(V_p\) for the sum with multiplicities in the zeroth moment. The moment insertion cannot lower this valuation. At the pole \(x=0\), the coefficient \(c_h\) of order \(1\le h\le N+1\) has valuation at least \(V_p-(N+1)v_p(70)-r(N+1-h)\), by expanding \((70-p^rX)^{-N-1}\) in a power series. Reflection does the same at 70. Thus all rows are cleared by
\[
 L\,70\prod_{p\in\{2,3,5,7\}}p^{\max(0,(r_p+v_p(70))N-V_p)}
\]
where \(L=\operatorname{lcm}(1,\ldots,\max(N,2(T-B)n+3))\). Monic division up to sign gives integer polynomial coefficients and degree at most \(2(T-B)n+2j-2\) for the quotient. The factor before \(L\) makes the pole coefficient \(c_h\) divisible by \(p^{r(h-1)}\), enough for the endpoint power in each integrated term. All remaining primitive indices divide \(L\). For every other prime the poles are separated and endpoints are units. The finite-field test deletes each admitted prime once. \(V_p\) is exact for the zeroth moment, while the normalizer is sufficient and may not be optimal.

The three rational rows have rank three for each \(n\) if the real weight has fixed nonzero sign on the two interiors apart from isolated roots, every numerator root in \(t\) belongs to \([0,49]\), and \(Tn+2\ge N\). Indeed a polynomial \(Q(t)\) of degree at most two killing both interval integrals must change sign inside \((0,25)\) and \((25,49)\), so that it has exactly one root in each. Write \(N_*(t)=Q(t)N_0(t)\), \(D'=\deg N_*=Tn+2\). In the local coordinate \(z=x/(70-x)\), the residue at \(x=0\) is up to a nonzero scalar
\[
 [z^N](1+z)^{2N-2D'}\prod_{\rho:N_*(\rho)=0}
 [(1225-\rho)(1+z^2)-2(1225+\rho)z],
\]
with roots counted with multiplicity. Substitute \(z=-v\). Each quadratic has strictly positive coefficients, and the series \((1-v)^{2N-2D'}\) has nonnegative coefficients. Since \(D'\ge N\), the coefficient of \(v^N\) is strictly positive. Hence \(Q\) cannot kill the residue. Subtracting the log-column multiples from the integral columns preserves rank.

On each physical gap the secular equation with positive exponents \(m_i\), incorporating the insertion, is \(0=\sum_i m_i(1225-r_i)/(t-r_i)+(N+1)-\sum_i m_i\). Its derivative is strictly negative and its limits at the endpoints are opposite infinities. The unique zero is the only nonzero extremum. On the coefficient circle \(|x|=R,\ R^2<70\cdot28\), each \(|(x-v)/(70-x)|\) for a numerator root \(28\le v\le42\) reaches its maximum at \(-R\), by differentiating its square in \(\cos\arg x\). Unpaired numerator factors also reach their maxima there. Pair \(N\) roots in the cases used and bound the last pole factor by \((70-R)^{-1}\).

## Necessary and sufficient endpoint test for the four-endpoint rows

For \(N(x)=\sum_i n_i x^i\), pole index \(h\), and \(D=\max(h,\deg N+3-h)\), write \(L=\operatorname{lcm}(1,\ldots,D)\). At \(5<p\le D\), let \(P\) be the largest power of \(p\) at most \(D\). Extend \(n_i\) by zero outside its support. The rational term for adjacent endpoints \(u,v\) and insertion \(x^j\) is
\[
 \rho_{j,u,v}=\sum_{a\ne0}n_{h-j+a}(v^a-u^a)/a .
\]
After multiplication by \(P\), terms with \(P\nmid a\) reduce to zero modulo \(p\). For \(a=Pt\) with \(0<|a|\le D\), \(p\nmid t\). The endpoints are units and \(v^{Pt}\equiv v^t\bmod p\), including negative \(t\). Hence
\[
 P\rho_{j,u,v}\equiv \sum_{t\ne0}n_{h-j+Pt}(v^t-u^t)/t\pmod p.
\]
The normalizer at this prime has valuation \(v_p(P)\). Therefore dividing it by \(p\) succeeds exactly when the finite sums vanish for all twelve pairs of moments and intervals. The log coefficient \(n_{h-j}\) is already an integer. This criterion also covers auxiliary factors and repeated roots.

The direct endpoint audit at \((41,61,41,41;100)\) covers all 655 prime-index pairs for \(n=1,\dots,8\). There is exactly one extra endpoint-level saving over the common derivative test, at \(n=6,p=11,P=121\). This finite example establishes no positive density of extra primes.

## Reproduction

Run aexact.py for exact rational primitives, rank, Sturm counts and independent quadrature. The --rounded flag runs the three-moment perturbed schedule. The program aexact_cartier.py exhaustively checks the abstract criterion at five node systems, totaling 195,025 multiplicity vectors, and both explicit reflected denominator examples. The program aexact_endpoint.py compares the top-power rule with the direct rational primitive in all twelve entries at every tested prime.

### A band where endpoint cancellations are impossible

There is a range where the previous criterion has exactly the same answer as the common-derivative criterion. Take \(p>5,\ p^2>D\), assume
\[
 A=\lfloor h/p\rfloor,\qquad B'=\lfloor(\deg N+3-h)/p\rfloor,\qquad
 B'\ge0,\quad A+B'\le3 ,
\]
and assume \(N(x)\bmod p\) has a nonzero root of multiplicity at least \(p\), e.g. at least one endpoint weight is \(\ge p\). For a fixed \(j\), write \(c_t=n_{h-j+pt}\bmod p\); the possible \(t\)'s belong to \([-A,B']\), uniformly in \(j\). The rational Laurent polynomial \(G(x)=\sum_{t\ne0}c_t x^t/t\) must take the same value \(C\) at all four distinct endpoints if the actual rows admit the deletion. The polynomial \(x^A(G-C)\) has degree at most \(A+B'\le3\) and four distinct roots. Thus \(G=C\) identically, so every \(c_t\) with \(t\ne0\) vanishes.

The remaining class of \(x^{j-h-1}N(x)\,dx\), modulo exact differentials, is determined by \(\sum_t c_t x^{t-1}=c_0/x\). Indeed the Cartier extraction on Laurent monomials drops every non-\((-1\bmod p)\) term, and sends \(x^{pt-1} dx\) to \(x^{t-1}dx\). Multiplying the input by \((x-z)^p=x^p-z\) multiplies the extraction by \(x-z\). At any nonzero \(z\in\mathbb F_p\) of multiplicity at least \(p\) in \(N\), this extraction must vanish, so \(c_0=0\) as well. (One may also use a nonzero root in an algebraic closure, with coefficientwise Frobenius.) Thus deletion at the actual endpoints is equivalent to common differential exactness for this band. At the proposed weights the verifier checks all 114 such \((n,p)\) in the eight blocks. This band result requires no distribution assumption about the numerator coefficients.
