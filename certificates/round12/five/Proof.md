# A barrier for reflected pure two-log integrals

**Theorem.** For each integer \(5\le S\le3000\), take \(S/2\le x_0<x_1<x_2<S\) with integer endpoints and \(\gcd(S,x_0,x_1,x_2)=1\). Require the two successive ratios of \(x/(S-x)\) to be multiplicatively independent rational \(2,5\)-units. Of the 4,360 triples, 4,357 have exponentially growing cleared uniform error at every numerator degree in the model below. For the three others the indicated coefficient/error exponents are strictly unattainable, even with arbitrarily many real-rooted auxiliary factors on the interval.

| \(S\) | Endpoints | Certified profile-exponent lower bound |
|---:|---|---:|
|18|9, 10, 12|52.40|
|234|117, 130, 144|17.021|
|342|171, 190, 192|35.810|

If \(d\le3n/2+O(1)\), only \(S=234\) escapes the elementary pole test. Crossing the reflection center, modifying the clearing, using arithmetic cancellation between integrals, or sharpening the coefficient estimate below the absolute Cauchy profile changes the model.

## Arithmetic hypothesis

Put \(s=x(S-x)\), \(L=x_2(S-x_2)\), \(U=x_0(S-x_0)\), and \(T=S\,\mathrm{lcm}(S,x_i,S-x_i:0\le i\le2)\). The integrand is \(P(s)/s^{n+1}\). The integer polynomial \(P\) has degree \(d\) and all its roots in \([L,U]\). The integer multiplier used to repair the prime contents has already been included in \(P\). The Round 11 termwise clearing requirement is
\[
 T^{n-j}\mid [s^j]P \qquad(0\le j<n).
\]
The two analytic bounds below need only the constant-coefficient part \(T^n\mid P(0)\). To verify the stated interpretation, for \(p\mid T\) put \(r=v_p(T/S)\). The polynomial \(s=p^r X(S-p^rX)\), divided by \(p^{v_p(T)}\), has integral coefficients and nonconstant reduction modulo \(p\). Thus the least coefficient valuation after substitution equals \(\min_j(v_p([s^j]P)+jv_p(T))\). Terms attaining the minimum evaluate a nonzero polynomial at a nonconstant polynomial over the residue field. The content is also multiplicative by the same reduction argument. In addition pay the full lcm through \(\max(n,2d-2n-1)\). The polynomial part of the integrand has degree at most \(2d-2n-2\) in \(x\).

Reflection gives equal coefficients at the poles and simple-pole primitive \(\log(x/(S-x))\). At \(S=18\) the two logarithms are exactly \(\log(5/4)\) and \(\log(8/5)\). Scaling this triple by four gives \(S=72\) with endpoints \(36,40,48\). The inherited four-number integral on \(36,40,45,48\) has only the pole at zero; its primitive is \(\log x\), so grouping its intervals at 40 gives \(\log(10/9)\) and \(\log(6/5)\). Reflection would also require control on \([24,36]\).

Write \(u=d/n\). The uniform error profile is the full lcm times \(\|P(s)/s^n\|_{[L,U]}\); the leftover factor \(1/s\) changes only constants. The coefficient profile is the full lcm times \(\inf_{v>0}|P(-v)|/v^n\). The negative-real Cauchy estimate in Round 11 takes \(v=R(S+R)\); the infimum includes every permissible \(R\). The actual residue may be smaller. For these estimates the standard small-linear-form argument charges the quotient of coefficient growth by error decay.

Use \(\psi(X)>.99995X\) for \(X\ge e^{20}\). Broadbent–Kadiri–Lumley–Ng–Wilk, arXiv:2002.11068v2, Appendix A, Corollary 15.1, (A.30), printed p. 25, bounds \(|\psi(X)/X-1|\) for \(X\ge e^b\) by \(\max(.94e^{-b/2},1.93378\cdot10^{-8})\) when \(\log11<b\le19\log10\). Take \(b=20\); the first 20 terms of the exponential series give \(e^{10}>18800\). There is no prime deletion. The logarithmic cost of the lcm is at least \(n\ell-O(1)\), where \(\ell=.99995\max(1,2u-2)\).

## Pole and mean inequalities

Let \(A\) be the absolute leading coefficient. Put \(c=(U-L)/4\), \(\rho=(\sqrt U+\sqrt L)^2/(U-L)>1\), \(B=(\sqrt U+\sqrt L)^2/4\), and \(R(s)=P(s)/s^n\). The leading coefficient is a nonzero integer and \(|P(0)|\ge T^n\), so \((\log A)/n\ge\max(0,\log T-u\log U)\).

Use \(s=(L+U)/2+c(w+w^{-1})\). The unit circle parametrizes \([L,U]\). For \(r\in[L,U]\), the roots of \(s(w)-r\) are on that circle, and the angular mean of \(\log|s(w)-r|\) equals \(\log c\). For \(s(w)\) the roots are \(-\rho,-1/\rho\), giving mean \(\log(c\rho)=\log B\). These follow from the circle mean of \(\log|e^{it}-z|\), equal to \(\log\max(1,|z|)\) by the logarithm series and radial limiting at its integrable singularity. Hence
\[
 n^{-1}\log\|R\|\ge \max(0,\log T-u\log U)+u\log c-\log B.
\]
For \(w_0=-\rho\), the rational function
\[
 R(s(w))\,w^{-(d-n)}
 \left(\frac{w-w_0}{ww_0-1}\right)^n
\]
is analytic on the exterior disk, including \(w_0\) and infinity. The two auxiliary factors have modulus one on the boundary. Evaluation at \(w_0\) and the maximum principle, using \(|s'(w_0)|(w_0^2-1)=c(\rho-\rho^{-1})^2=4LU/(U-L)\), yield
\[
 n^{-1}\log\|R\|\ge \log\frac{T(U-L)}{4LU}-(u-1)\log\rho.
\]
For \(S=18\), \(L=72,U=81,T=6480\). At \(u\le1.5+o(1)\) the cleared lower exponent is at least \(.99995+\log(5/2)-\tfrac12\log(17+12\sqrt2)>0.15\). For arbitrary triples let \(E(u)\) be \(\ell\) plus the maximum of the two displayed lower bounds.

## Coefficient estimate

For \(u>1\) and \(v>0\), positivity of all roots gives
\[
 |P(-v)|\ge T^n(1+v/U)^d,\qquad |P(-v)|\ge(v+L)^d .
\]
After division by \(v^n\), minimizing each expression gives the common term \(F(u)=u\log u-(u-1)\log(u-1)\), with \(F(1)=0\). Thus the normalized coefficient costs at least \(J(u)=\ell+\max(\log(T/U),(u-1)\log L)+F(u)\) per \(n\), up to \(O(1/n)\). If \(E<0\), an exponent \(\mu\) is ruled out by \(J+\mu E>0\). If \(E>0\), the uniform error profile itself grows exponentially. At \(u\le1\) the pole inequality increases as \(u\) decreases and its value after clearing is positive at 1 throughout the census. For \(u\ge20\) the first inequality increases because \(c\ge1\) on the actual triples, and \(.99995\cdot38>\log B\).


## The three integer endpoint obstructions for \(S=18\)

The two preceding analytic inequalities alone give \(12.119\) for this triple. The following additional arithmetic brings the bound to \(52.40\). Thus **none of the 4,360 models** can improve the inherited exponent \(14.5537\).

Let \(\sigma\) be the root-counting measure of \(P\) divided by \(n\), with total mass \(u=d/n\). Write \(a=(\log A)/n\) and let \(\gamma_r=\sigma(\{r\})\). For \(r=72,80,81\), the integer \(r\) divides \(T=6480\). Therefore \(P(rX)/r^n\) has integer coefficients by the termwise clearing. Factor \(P=(s-r)^hG\), \(h=n\gamma_r\). When \(h\le n\), Gauss' lemma at each prime shows that \(r^{n-h}\) divides the coefficients of \(G(rX)\): the other factor \((X-1)^h\) is monic and primitive. Since \(G(r)\) is a nonzero integer, \(\log|G(r)|\ge (n-h)\log r\). The latter inequality also holds at \(h>n\) because its right-hand side is negative. Consequently
\[
 a+\int d_r(v)\,d\sigma(v)\ge\log r,\quad
 d_r(v)=\begin{cases}\log|v-r|,&v\ne r,\\\log r,&v=r.\end{cases}
\]
The atom at \(r\) is essential. The pole similarly gives \(a+\int \log v\,d\sigma\ge\log6480\).

For any subinterval \(I=[l,h]\subset[72,81]\), its angular mean as above gives the uniform error cost
\[
 E_{\rm actual}\ge\ell+a+\int p_I(v)\,d\sigma(v)-\log B_I-O(1/n),
\quad
 p_I(v)=\log c_I+
 \operatorname{arcosh}\!\left(\max\left(1,\frac{|v-(l+h)/2|}{2c_I}\right)\right),
\]
where \(c_I=(h-l)/4\), \(B_I=(\sqrt h+\sqrt l)^2/4\). The formula for exterior points follows from the quadratic equation for the two roots in the angular-mean proof.

The file \(\texttt{trace_dual.json}\) supplies rational \(\lambda_I>0\) on 94 intervals with endpoints on the 128-part mesh, \(\sum\lambda_I=1\), four nonnegative \(\nu_r\) for \(r=0,72,80,81\) with total at most 1, and \(0\le\kappa\le1\). Use \(d_0(v)=\log v\) and \(t_r=r\) for the three positive \(r\), \(t_0=6480\). Average the mean inequalities with \(\lambda_I\), use the four arithmetic inequalities with \(\nu_r\), and use \(\ell\ge\eta(1-3\kappa+2\kappa u)\), \(\eta=.99995\). Since \(a\ge0\), this gives
\[
 E_{\rm actual}\ge C+\int B(v)\,d\sigma(v)-O(1/n),
\quad
 C=\eta(1-3\kappa)+\sum_r\nu_r\log t_r-\sum_I\lambda_I\log B_I,\quad
 B(v)=2\eta\kappa+\sum_I\lambda_I p_I(v)-\sum_r\nu_r d_r(v).
\]
On the three singled-out atoms \(B\) is evaluated separately. In each ordinary grid bin use the maximum endpoint distance for each upper bound on \(d_r\), ignoring its exceptional atom, and the minimum distance to the interval midpoint for each lower bound on \(p_I\). The code certifies \(C+3\min(0,\inf B)>-.13159\). This covers \(1\le u\le3\); outside this range the original analytic bounds suffice. Taking the maximum with the previous error bound on this range in the rational bisection test gives \(J+52.40 E_{\rm actual}>0\) asymptotically. No solver is required to verify the supplied dual.

## Finite certificates

Remove prime factors 2 and 5 from each numerator and denominator of \(x/(S-x)\). Group the odds ratios by their remaining reduced rational factor. Three members of a group give pure consecutive ratios; their two integer difference vectors in the valuations at 2 and 5 must have nonzero determinant. The enumeration retains primitive representatives. It treats odd and even \(S\) and includes triples whose individual endpoints are not smooth. Reflection yields the same classification for triples on the other half.

On \(1\le u\le20\), dyadic bisection certifies the positive lower bound for \(E\), or \(J+\mu E\) on the three exceptions. Each cell uses the left endpoint for the increasing terms \(\ell,F,(u-1)\log L,u\log c\) and the right endpoint for the decreasing terms \(-(u-1)\log\rho,-u\log U\). The verifier uses scaled integers, integer square root, and 26 terms of the atanh series after binary range reduction. The tail of the logarithm series is less than one scaled unit. It computes exact rational triples for \(((s-72)(s-80)(s-81))^j/s^{2j+1}\) at \(j=1,3,5\), proves the primitive by differentiation, isolates the two nonzero stationary points by Sturm, and cross-checks the two \(j=1\) integrals with independent 170-digit quadrature.
