# A prime-deleted three-factor form for the logarithms of 2 and 3

Let \(B\in\{23,25,27\}\), \(a=(B-1)/2,\ b=(B+1)/2,\ N=Bn\), with integer \(n\ge1\). Write \(u=x-35,\ t=u^2,\ D=1225-t=x(70-x)\). Use the three rational functions
\[
 f_j(x)=\frac{t^{an+j}(t-25)^{bn}(t-49)^{bn}}{D^{N+1}},\qquad j=0,1,2 .
\]
Integrate each on \([35,40]\) and \([40,42]\), giving \(I_{j1},I_{j2}\). For \(B=27\) they prove at every coefficient height \(H=\max(|u_1|,|v_1|)\ge1\)
\[
 |w+u_1\log 2+v_1\log 3|>2^{-10029020218947520508672}H^{-4.052934778}.
\]
Taking \(u_1=0,v_1=q\ge1\) gives the effective irrationality exponent \(5.052934778\) for \(\log3\). A simpler small-intercept certificate with \(B=23\) gives exponent 4.080522 at loss 119257 bits. Additional all-height pairs for the \(B=25\) profile are proved by the prime-sum bridge.

## Exact rational form and normalization

Reflection gives the same coefficient \(A_j\) at \(x^{-1}\) and \((70-x)^{-1}\). Thus \(I_{ji}=A_jL_i+r_{ji}\), \(r_{ji}\in\mathbb Q\), where \(L_1=\log(4/3), L_2=\log(9/8)\). Put \(L=\operatorname{lcm}(1,\dots,(B+1)n+3)\), \(C_0=70\,2^{(4B-7b)n} L\). All three \(C_0 A_j,C_0r_{j1},C_0r_{j2}\) are integers. Here are the denominator details. The polynomial quotient on division has integer coefficients and degree at most \(2(a+2b-B)n+2j-2=(B+1)n+2j-2\), so \(L\) clears its primitive. For a pole of order \(h\ge1\) at 0 the partial fraction coefficient is the coefficient at degree \(N+1-h\) in the Taylor expansion of the numerator times \((70-x)^{-N-1}\). At \(p=2,3,5,7\) put \(r=(3,1,1,1)\) respectively, and \(T=v_p(70)\). These \(r\)'s bound the valuations of all endpoints and their reflections. After substituting \(p^r X\) in the numerator, its coefficient valuation is at least \(V=(7bn,2bn,2Bn,2Bn)\), as follows by multiplying the integer linear factors at \(35,30,40,28,42\). The extra moment has integral coefficients and cannot reduce \(V\). The denominator series has valuation at least \(-(N+1)T\) after this substitution because \(r\ge T\). Thus the pole coefficient has valuation at least \(V-(N+1)T-r(N+1-h)\). The factor \(70\,2^{(4B-7b)n}\) increases this to at least \(r(h-1)\); this uses \(2b\ge B\). All other primes have integral Taylor coefficients. Reflection gives the identical clearing at 70. Integration of nonsimple poles costs a divisor of \(L\) and the cleared endpoint powers. This establishes the claimed integral normalization.

## Why a positive fraction of the lcm can be deleted

For \(p>7\) let \(r_0=(an+j)\bmod p,\ r_1=bn\bmod p,\ r=N\bmod p\). Over \(\mathbb F_p(u)\) the differential \(f_j(x)\,dx\) is a \(p\)-th power times a polynomial in \(u^2\) times \(du\). The polynomial is
\[
 y^{r_0}(y-25)^{r_1}(y-49)^{r_1}(1225-y)^{p-1-r},\qquad y=u^2 .
\]
This follows by taking every \(p\)-th power out of the numerator and replacing the denominator by a \(p\)-th power and the last numerator factor. The degrees in \(y\) lie between \(r_0\) and \(r_0+2r_1+p-1-r\). If this closed interval misses every integer congruent to \((p-1)/2\bmod p\), each monomial \(u^{2d}\) has a polynomial antiderivative in characteristic \(p\). The \(p\)-th power has zero derivative, so the original rational differential is exact. Its Laurent coefficients at \(x^{kp-1}\) vanish for every signed integer \(k\), in the expansions at both finite poles, and likewise in the polynomial part by its expansion at infinity. These are precisely the coefficients whose nonsimple primitives or polynomial primitives introduce a multiple of \(p\). Even if \(p^2\mid L\), dividing the normalization by \(p\) leaves these primitives integral at \(p\). Each remaining term needs only the other prime factors of \(L\). The simple-pole coefficient itself was \(p\)-integral before multiplication by \(L\).

Put \(s=N/p\), and
\[
 E(s)=\{as/B-1/2\}+2\{bs/B\}-\{s\}.
\]
Use primes \(7<p\le (B+1)n\) with \(E(s)<0\), excluding primes dividing
\[
 \prod_{j=0}^{2}(2an+2j+1)\prod_{d=0}^{6}(2bn+d).
\]
Then the preceding test holds for all three moments. Indeed let \(h_p=(p-1)/2\) and \(k\) be the smallest integer at least \(r_0\) congruent to \(h_p\bmod p\). The first exceptions ensure \(k>r_0\). Then \((r_0-k)/p=\{r_0/p-h_p/p\}-1\). The upper degree bound minus \(k\), divided by \(p\), is at most \(E(s)+(j+1/2)/p-1/p\), by \(\{x+h\}\le\{x\}+h\) for \(h\ge0\). Since \(2pE(s)\equiv2bn\bmod p\), the second exceptions and \(E(s)<0\) imply \(E(s)<-3/p\). This gives strict negativity for \(j\le2\). Write \(\Phi\) for the product of the admitted primes; the normalization \(C=C_0/\Phi\) is integral on all three rational rows.

The function \(E\) is right-continuous with period \(B\). Its breakpoints are integers, \(B k/b\) and \(B(k+1/2)/a\), and its slope is \(b/B>0\) between them. Thus its open-sign region is an explicit union of left-closed, right-open intervals. The verifier partitions at every breakpoint, clips at the unique linear zero, and uses the exact rational endpoints also in the prime estimates. At \(B=27\) there are 13 such intervals per period. The nonzero prime saving is possible because the central zero is separated before the parity test on the support. Using only an upper bound for the degree overlooks these chambers.

## Nonvanishing at every index

As a differential in \(t\) the common weight is
\[
 W(t)\,dt=\frac{t^{an-1/2}(t-25)^{bn}(t-49)^{bn}}{2(1225-t)^{N+1}}\,dt .
\]
Consider the three moment sequences indexed by \(j\ge0\), from integrating \(t^jW\) over \([0,25]\), \([25,49]\), and taking its residue at 1225. The latter is \(A_j\) up to a fixed nonzero sign because \(t=(x-35)^2\) is an ordinary local coordinate at the pole. All three satisfy the same recurrence of order three. Integrate the derivative of
\[
 t^j t(t-25)(t-49)(t-1225)W(t).
\]
It vanishes after integration because of the endpoint zeros, and a derivative has zero residue at 1225. After division by \(W\) the derivative is \(t^j\) times a polynomial of degree at most three, with leading coefficient \(j+5/2+(a+2b-B)n>0\). A linear combination of the three columns vanishing at \(j=0,1,2\) therefore vanishes at all \(j\). But the residue equals \(1225^j\) times a nonzero degree-\(N\) polynomial in \(j\), by differentiating \(t^j\) times the analytic factor nonzero at 1225. The two real integrals are \(O_n(49^j)\), so the residue coefficient must vanish. The second real integral has constant sign and has modulus at least \(c_n 35^j\) by integrating on \([35,36]\). The first is \(O_n(25^j)\), forcing the second coefficient to vanish too. Finally the first integral is nonzero. This proves rank three at each \(n\) for the first three rows. Subtracting the logarithm column from the real columns leaves the rational rows \((A_j,r_{j1},r_{j2})\) of the same rank.

## Global bounds and coefficient height

Use binary logarithms \(U\) for an upper bound on \(\log_2\max_{0\le t\le49} t^{a/B}|t-25|^{b/B}|t-49|^{b/B}/(1225-t)\). On each of \([0,25]\), \([25,49]\) the exact Sturm test counts one interior stationary point. Rational bisection for 72 iterations followed by outward logarithms gives the printed upper bounds. The same Sturm tests run on the actual 24 moment integrands at each \(B\) in the finite audit. For arbitrary \(n,j\) the secular derivative equation after clearing poles is a constant plus a sum of simple-pole terms with positive numerators proportional to \(1225-r\) for \(r=0,25,49\); its derivative is strictly negative in every gap. The length bound on the two intervals and \(t^j\le49^2\) give \(\lvert I_{ji}\rvert<2^{14+UN}\) for every \(n\).

For the coefficient apply Cauchy's coefficient formula at radius \(R=24.364,24.43,24.486\), respectively, to the Taylor coefficient at degree \(N\). The numerator has more than \(N\) linear factors in \(x\) with real zeros in \([28,42]\). Pair any \(N\) of them with denominator factors \(70-x\). For each zero \(v\), \(|(x-v)/(70-x)|\) on this circle is maximal at \(-R\), since \(R^2<70v\) (differentiate the square as a function of \(\cos\arg x\)). Every unpaired numerator factor is also maximal there. The remaining pole denominator has modulus greater than one. With \(T=(35+R)^2\), write \(V\) for the resulting upper bound
\[
 \frac{a}{B}\log_2 T +\frac bB\log_2((T-25)(T-49))-\log_2(R(70+R)).
\]
The extra factor from the moment is at most \((35+R)^4<2^{24}\), giving \(|A_j|<2^{24+VN}\).

For \(N\ge2^{70}\) use the deletion chambers restricted to \(B/(B+1)\le s\le2^{18}\). Every prime-sum endpoint is at least \(2^{52}>e^{35}\). Broadbent et al., arXiv:2002.11068v2, Appendix B Table 8, printed p. 26, with the later rows, gives \(|\psi(x)-x|/x\le2.36034\cdot10^{-8}\) at \(x\ge e^{35}\). Rosser and Schoenfeld, Theorem 13 (3.36), p. 71, gives \(\psi(x)-\theta(x)<1.42620\sqrt x\). Thus \(1-5\cdot10^{-8}\le\theta(x)/x\le1+2.361\cdot10^{-8}\) in this range. Each retained interval \([l,h)\) contributes at least \(N[(1-5\cdot10^{-8})/l-(1+2.361\cdot10^{-8})/h]\), or zero, whichever is larger. The verifier sums on a downward \(10^{-22}\) grid. The ten exceptional integers cost at most \(10\log(4N)\). The script conservatively charges another \(\log(4N)\) per chamber and uses the same upper bound for \(\psi((B+1)n+3)\). This proves \(\log_2 C<cN\) with \(c\) printed in the transcript. All conversion factors and integer roundings go outwards.

For \(H=\max(|u_1|,|v_1|)\ge1\), take \(A=2u_1+3v_1,\ B'=u_1+2v_1\); then \(AL_1+B'L_2=u_1\log2+v_1\log3\) and \(|A|+|B'|\le8H\). Put \(h=-U-c>0,\ G=V+c\) and choose
\[
 n=\lceil2^{70}/B\rceil+\lceil(\log_2 H+18)/(Bh)\rceil .
\]
Every \(C(AI_{j1}+B'I_{j2})\) has modulus less than \(1/2\). For at least one \(j=0,1,2\) its difference from \(CA_j(w+AL_1+B'L_2)\) is a nonzero integer, by rank three and integral clearing. The desired linear form thus exceeds \(1/(2C|A_j|)\) in modulus. Using \(N\le2^{70}+2B+(\log_2H+18)/h\) gives exponent \(G/h\) and loss \(\lceil25+G(2^{70}+2B)+18G/h\rceil\), which yields the stated results.

For the complementary all-height rows, Broadbent Corollary 2.1 (p. 4) gives \(\theta(x)\le(1+\delta)x,\ \delta=2\cdot10^{-8}\), at every \(x\). Their Corollary 15.1 (A.30, p.25), applied at \(b=\log x\) for \(11<x\le10^{19}\), and Table 8 above that range give \(\theta(x)\ge(1-\delta)x-2.37\sqrt x-11\) using (3.36). Also \(\psi(x)\le(1+\delta)x+1.42620\sqrt x\). For rational \(\epsilon>\delta\), completing the square replaces both square-root losses by a slope change \(\epsilon-\delta\) and the indicated intercepts in global_row. Charge at most \(\log210\) for all four endpoint primes. The ten exceptional factors cost at most \(N/2^{15}+140\) by maximizing \(10\log(4N)-N/2^{15}\). This gives \(\log_2 C<cN+C_1\) for every \(n\), with the explicit finite-certificate constants. Take \(n=\lceil(\log_2H+18+C_1)/(Bh)\rceil\) in the same rank argument. This calculation is independent of the further sharp all-height prime-mesh bounds for \(B=25\).

## What the old profile loses

The archived sharp Round 12 weights \(w_i\) on the 23 factors have common denominator \(10^{11}\), with a central linear factor and other factors of degrees \(d_i\). The continuous support-gap condition for their normalization is
\[
 \{w_0 s-1/2\}+\sum_{i>0}d_i\{w_i s\}<\{s\}.
\]
Its necessary inequalities \(\{w_i s\}\le1/d_i\) for all \(i>0\) with \(d_i>1\) reduce a whole period of \(10^{11}\) unit cells to 300 candidates. The small C++ filter intersects the closed intervals \([hD/w,(h+1/d)D/w]\) with closed unit cells, where \(D=10^{11}\) and \(w\) is the integer weight numerator. It uses 128-bit products, bounded by \(8D^2\). Each surviving unit cell is divided at every change of a floor, including the shifted central half-integer. The exact rational affine inequality has no open solution. This certifies the failure of the support-gap method on those particular weights. Parity rounding can only create polynomial total exceptional prime content. Indeed, a changed floor with a bounded shift of size at most \(3/p\) forces \(p\mid 2w n+s\) for one of finitely many integers \(|s|\le6D\), after clearing \(2D\). Without any floor change an accepted prime must satisfy \(0\le E(n/p)\le3/p\), and \(2pE(n/p) = n + kp\) since the weighted total degree is \(3/2\). Such primes divide one of \(n+s,\ |s|\le6\). Prime divisors of finitely many such nonzero linear factors contribute \(O_D(\log n)\); finitely many indices where a factor vanishes do not affect the asymptotic statement. The exact Cartier coefficients or joint endpoint cancellations can have other zeroes.

The verifier recomputes all rational primitives by expanding \(t=1225-D\) before integrating each power of \(D\). It tests the predicted common prime factors, exact rank, and the eight small indices for every profile. At \(n=1,2\) it checks both intervals for each moment against independent high-precision quadrature. No floating-point search enters the certificate. The diagnostic search underlying the three-factor candidates is included separately.
