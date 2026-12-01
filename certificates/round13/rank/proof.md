# Nonvanishing by moments at one index

Put \(w=-1+2i\), let \(y=t^2\), and let \(R=5N(y)/(25-y)^{C+1}\), where \(C\) is a nonnegative integer and \(N\) is a nonzero real polynomial with \(N(25)\ne0\). Use any path from \(\bar w\) to \(w\) homotopic to the line segment in the complement of the poles. Write \(N=y^a\prod P^{b_P}\), taking distinct nonconstant irreducible factors \(P\ne y\), and set
\[
 L=(25-y)\operatorname{rad}\!\left((y^2+6y+25)\prod P\right),\qquad d=\deg L.
\]
The denominator exponent and every multiplicity in \(N\) can vary with the index. The result only needs this radical degree. In the Bai and Zeilberger–Zudilin families \(d=3\).

Define the moments \(I_j=i\int_{\bar w}^w t^{2j}R(t)\,dt\) and \(B_j=-\operatorname{Res}_{t=-5}(t^{2j} R(t))/2\). The two vectors of length \(d\) with entries \(I_j,B_j\), \(0\le j<d\), are linearly independent over the reals. When \(N\) has rational coefficients, \(A_j=I_j-B_j\pi\) is rational, and \((A_j)\) and \((B_j)\) are also independent. In particular, for every pair of integers \(q\ne0,p\), at least one of the \(d\) rational numbers \(qA_j+pB_j\) is nonzero. This conclusion holds at every single index.

**Proof.** For \(j\ge0\), direct differentiation gives
\[
 \frac{(t^{2j+1}L(y)R(t))'}{t^{2j}R(t)}
 = U_j(y)=(2j+1)L+2y\left[L'+L N'/N+(C+1)L/(25-y)\right].
\]
This is a polynomial since \(yL\) clears all the displayed simple poles. Its leading coefficient is \(\mathrm{lc}(L)(2j+2d+2\deg N-2C-1)\), nonzero because the last factor is odd. The primitive in the numerator vanishes at both integration endpoints since \(L\) contains \(y^2+6y+25\). A rational derivative also has zero residue. Consequently both moment sequences obey the same homogeneous recurrence \(\sum_{r=0}^d [y^r]U_j\,s_{j+r}=0\). Any linear relation on their first \(d\) entries extends to all \(j\), hence to their two linear functionals on every polynomial insertion \(Q(y)\).

The residue functional is nonzero on \(Q=(25-y)^C\), since \(N(25)\ne0\). On insertions \((25-y)^{C+1}y^j\) it vanishes, while the integral functional cannot vanish for all \(j\). Indeed write \(N=\sum c_k y^k\). Apart from a fixed nonzero real factor, the last integrals equal the imaginary parts of
\[
 w^{2j+1}S(j),\qquad S(z)=\sum_k c_k w^{2k}/(2z+2k+1).
\]
The rational function \(S\) is nonzero since its nonzero summands have distinct poles. Thus its values are nonzero for large \(j\) and \(S(j+1)/S(j)\to1\) by comparing polynomial leading terms. If every imaginary part vanished, the ratio of two consecutive nonzero real quantities would converge to the nonreal number \(w^2=-3-4i\). This is impossible. The two functionals have rank two as claimed. Evenness pairs the pole terms; the simple-pole primitive is \(\log((5+t)/(5-t))\). Its increment is \(i\pi/2\), since the endpoint ratios are \((1\pm i)/2\), with the continuous argument remaining in the right half-plane on the line segment. Conjugate endpoints give rational contributions to \(I_j\) from every other primitive. This proves the rational assertion.

# Ramified primes and all moments

For \(A,B,C\) nonnegative integers take
\[
 R_j=5 t^{2A+2j}(t^4+6t^2+25)^B/(25-t^2)^{C+1},\quad j=0,1,2.
\]
Set \(D=\max(1,C,2(A+2B-C)+4)\), \(H=10B-5C\). Assume \(H\le4B\). Set \(s_5=\max(0,2(C-A-B))\). Write \(L_0=\mathrm{lcm}(1,\ldots,D)\). Let \(\Phi\) be the product of any chosen primes \(p\le D\) with \(p^2>D,\ p\nmid10\), for which all three \(R_j\) are rational derivatives over \(\mathbb F_p\). Then for
\[
 {\cal C}=5^{s_5}\,2^{4-\lfloor H/2\rfloor}\, L_0/\Phi
\]
both \({\cal C}A_j\) and \({\cal C}B_j\) are integers. The floor profile \(A=\lfloor1857n/5570\rfloor\), \(B=\lfloor3714n/5570\rfloor\), \(C=n\) has \(H\le4B\) and \(s_5\le2\), so a fixed leading factor 25 suffices even at the first index. For \(A=1857n,\ B=3714n,\ C=5570n\), \(s_5=0\), \(\lfloor H/2\rfloor=4645n\), \(D=7430n+4\).

**Proof.** Evenness gives the partial fractions \(P(t)+\sum_{r=0}^C c_r[(5+t)^{-r-1}+(5-t)^{-r-1}]\), where \(P\in\mathbb Z[t]\) by monic division up to sign, \(\deg P\le D-2\), and \(c_r\in\mathbb Z[1/10]\). In \(u=t+5\), \(c_r\) is the coefficient of \(u^{C-r}\) in the numerator divided by \((10-u)^{C+1}\).

Let \(\lambda=1+i\), \(\operatorname{ord}_\lambda(2)=2\), and replace \(u\) by \(\lambda^3 X\). In \((-5+\lambda^3 X)^4+6(-5+\lambda^3 X)^2+25\) the four linear factors have coefficients of valuations at least \(2,2,3,3\), since their constant terms are \(-4\pm2i,-6\pm2i\). The extra \(t^{2A+2j}\) has integral coefficients. The power series of \((10-\lambda^3 X)^{-C-1}\) has valuations at least \(-2(C+1)\). Comparing the coefficient of \(X^{C-r}\) gives
\[
 \operatorname{ord}_\lambda(c_r)\ge H+3r-2.
\]
At 5 replace \(u\) by \(5X\). The factor \(t^{2A+2j}\) is divisible by \(5^{2A+2j}\), the quartic by \(25\), and the series for \((10-5X)^{-C-1}\) has coefficients of 5-adic valuation at least \(-C-1\). The factor 5 in the numerator leaves
\[
 \operatorname{ord}_5(c_r)\ge2(A+j+B-C)+r .
\]

For each \(r\ge1\) the pole primitive is \(c_r[(5-t)^{-r}-(5+t)^{-r}]/r\). At either endpoint, the valuation of each of \(5\pm t\) is at most 3 at \(\lambda\), and at most 1 at either Gaussian prime over 5; their norms are 20 or 40. As \(L_0/r\in\mathbb Z\), the stated powers of 2 and 5 clear the integrated pole primitive locally. The same inequalities at \(r=0\) clear the extra \(1/2\) in \(B_j=-c_0/2\).

For the polynomial part let \(b_k=[(t-\bar w)^k]P(t)\) denote its \(k\)-th Taylor coefficient at \(\bar w\). Its coefficients are Gaussian integers. For \(k<B\), the full rational function has a zero of order \(B\) at that endpoint, so \(b_k\) is minus the sum of the \(k\)-th Taylor coefficients of the pole terms. The binomial coefficients in the latter are integers and the pole powers in their denominators increase by \(k\). Hence \(\operatorname{ord}_\lambda(b_k)\ge H-3k-5\). For \(k\ge B\) use just \(\operatorname{ord}_\lambda(b_k)\ge0\). The integrated polynomial is \(i\sum b_k(4i)^{k+1}/(k+1)\). In the first range its terms before division have valuation at least \(H+k-1\); in the second at least \(4(B+1)\ge H\). Since \(k+1\le D\), multiplication by \(L_0\) and the stated power of 2 clears the terms locally. At 5 the polynomial is already integral before division and \(L_0\) clears each \(k+1\).

For \(p\nmid10\) outside \(\Phi\) everything is integral after \(L_0\) clearing. At a prime in \(\Phi\) expand \(R_j\) as a derivative in the uniformizer \(u=t+5\). Its coefficient of \(u^{-r-1}\) vanishes when \(p\mid r\), including \(r=0\). Expand at infinity as a Laurent series in powers of \(t\). The coefficient of \(t^k\) similarly vanishes when \(p\mid k+1\). For \(k\ge0\) this is exactly the \(k\)-th coefficient of the polynomial part in the monomial basis, because the poles only contribute negative powers there. In the pole and polynomial primitives every \(p\)-divisible denominator index has only one factor of \(p\); its numerator already supplies that factor. Removing \(p\) from \(L_0\) is therefore valid. All primes are accounted for and reality of the two primitive coefficients finishes the argument. This endpoint arithmetic extends Bai v2, section 2, to simultaneous moment insertions; the derivative-at-infinity comparison avoids negative-index matching.

**An explicit deletion test.** In \(\mathbb F_p(t)\), remove the \(p\)-th powers and write the remaining numerator as \(y^{A\bmod p+j}(y^2+6y+25)^{B\bmod p}(25-y)^{p-1-(C\bmod p)}\). Its powers of \(y\) lie between \(A\bmod p\) and \(A\bmod p+2+2(B\bmod p)+p-1-(C\bmod p)\). If this closed interval avoids \((p-1)/2\bmod p\), no resulting monomial \(t^{2r}\) has \(p\mid2r+1\), so the entire polynomial has an antiderivative over \(\mathbb F_p\). Multiplication by the discarded \(p\)-th power preserves this property. This single uniform test covers all three rows.

The verifier computes the complete integral by independent rational partial fractions, exact nonzero minors, the recurrence on both rational columns, the arithmetic comparisons and removable-prime coefficients. It integrates the complex segment numerically at 170 decimal places only for the independent small-index check. The proof of rank is exact for every index.

The second audited schedule takes \(A=a,B=2a,C=\lceil5570a/1857\rceil\). Here \(A+B=3a\ge C\), so \(s_5=0\), and \(12a\le5C\) verifies \(H\le4B\). The optional factor 25 in its bridge can be retained throughout. The replay gives 36 exact additional rows, 39 moment-prime tests, 48 recurrence-coordinate comparisons, and six independent 130-relative-digit checks at \(a=1,2\).

# An entire band of primes which no three-moment clearing can remove

One might delete further primes by permitting nonzero logarithmic residues in characteristic \(p\). The multiplication by \(L_0/\Phi\) only requires the rational term's denominator to be prime to each deleted \(p\). In the top band the resulting opportunity can be ruled out exactly.

Let \(A,B,C\) be nonnegative integers, \(D=2(A+2B-C)+4\); suppose \(p\ge7\) is prime with \(C<p\le D\le2p\), \(2A\le p-1\), \(B\le C\). At least one of the three reduced fractions \(A_0,A_1,A_2\) (the rational part \(I_j-B_j\pi\), as in the first section) has denominator divisible by \(p\). Both schedules above meet the hypotheses at every prime at least 7 in their top band. Indeed \(c\) in the ceiling schedule satisfies \(c\ge5570a/1857\), yielding \(2a+4(2a)-2c+4 \le 2c+2\) for \(a\ge2\); for the floor schedule \(a\le1857c/5570,b\le3714c/5570\) gives the same bound at \(c\ge4\). The smaller values are direct. Since \(p\ge c+1\) this implies \(D\le2p\).

To prove the assertion, let \(Q=y^2+6y+25\), \(H=y^A Q^B(25-y)^{p-1-C}=\sum h_l y^l\) in \(\mathbb F_p[y]\). Write \(R=(3p-1)/2\), \(N=\deg H=A+2B+p-1-C\), and put \(h_l=0\) outside \([0,N]\). In characteristic \(p\) the full integrands are \(5y^j H/(25-y^p)\). Their polynomial parts at infinity have coefficient \(-5 h_{R-j}\) at \(t^{p-1}\), by expansion in negative powers of \(y^p\); \(N+j\le2p-1\) precludes any higher term. Taking polynomial part commutes with reduction because the original denominator is monic up to sign. The only antiderivative denominator divisible by \(p\) is from this polynomial coefficient, since all pole orders use \(r\le C<p\) and the polynomial degree is at most \(D-2<2p-1\). Its endpoint numerator \(w^p-\bar w^p=(4i)^p\bmod p\) is a unit in \(\mathbb Z[i]/p\). Accordingly the rational primitive for row \(j\) has a \(p\)-denominator if and only if \(h_{R-j}\ne0\).

Let \(V=Q(25-y)\) and \(T=AV+y[BQ'(25-y)-(p-1-C)Q]\). The exact formal identity \(yV H'=TH\) gives at every index \(l\) the relation
\[
 \sum_{i=0}^{3}((l-i)[y^i]V-[y^i]T)h_{l-i}=0.
\]
The coefficient of \(h_l\) is \(625(l-A)\). Suppose the three tested entries all vanished. Because \(D\) is even and at least \(p+1\), \(N\ge R-2\). If \(N\le R\), this contradicts \(h_N\ne0\). Otherwise \(A+p\le R<N<A+2p\) (the last inequality uses \(2B-C-1<p\)). No forward coefficient vanishes at \(R+1,\ldots,N\). The recurrence propagates the three zeros to \(h_N\), again a contradiction.

At smaller primes, simply checking the support of the polynomial remaining after Frobenius only gives the original test: any individually allowed obstruction indexed by \(s\) has Cartier representative \(t^{2(\lfloor A/p\rfloor+s)}Q(t^2)^{\lfloor B/p\rfloor}/(25-t^2)^{\lfloor C/p\rfloor+1}\). For \(p\le C\) it has a genuine higher pole because \(Q(25)=800\) is a unit for \(p\nmid10\). Cancellations between its coefficients or between its endpoint evaluations remain possible. The universal top-band result above is stronger because it uses the actual coefficients, including all possible cancellations.

For example, in the floor-index Bai schedule the pairs \((n,p)=(14,7),(22,11),(23,11)\) admit a common deletion even though all three support tests encounter forbidden monomials. In the first case \((A,B,C,D)=(4,9,14,20)\); the intervals \([4+j,14+j]\) all contain \(10\equiv3\bmod7\), while direct computation gives reduced numerator and logarithmic coefficients with denominators prime to \(7\) in all three moments. The corresponding cutoff, initial interval, and residue for the other two cases are \((30,[7,23],5\bmod11)\) and \((32,[7,24],5\bmod11)\). These examples only yield isolated improvements. They establish that the support test below the top band is genuinely incomplete.

# Necessary and sufficient test at every prime of exponent one in the lcm

Here is an exact refinement of the residual-support test, including coefficient cancellation and endpoint cancellation. For \(p\ge7\) prime, \(p\le D<p^2\), write \(A=pA_1+a,\ B=pB_1+b,\ C=pC_1+c\), \(0\le a,b,c<p\), and set
\[
 H(y)=Q(y)^b(25-y)^{p-1-c}=\sum_k h_k y^k\pmod p .
\]
Use zeros outside the support of \(H\). Write \(r(A,B,C;j)\) for the real rational part \(I_j-B_j\pi\) in the first section. For \(j=0,1,2\),
\[
 p\,r(A,B,C;j)\equiv
 (-1)^{(p-1)/2}\sum_{s=0}^{3}h_{(p-1)/2+sp-a-j}\,r(A_1+s,B_1,C_1;0)\pmod p .
\]
In this sum every term having a nonzero coefficient has denominator prime to \(p\). Thus the vanishing of the right hand side for all three \(j\) is necessary and sufficient for removal of \(p\) from the three-moment lcm. The \(\pi\)-coefficients have denominators divisible only by 2 and 5 already.

**Proof.** Reduce the rational differential modulo \(p\). For a Laurent polynomial differential, retain only terms \(u^{lp-1}du\) and send them to \(u^{l-1}du\), leaving coefficients in \(\mathbb F_p\) unchanged. This operation \(C_p\) extends to rational differentials by writing any rational differential as \(\sum_{i=0}^{p-1} f_i(t)^p t^i dt\) and sending it to \(f_{p-1}(t)dt\). Such a decomposition is unique: multiply through by a common \(p\)-power polynomial denominator and collect powers modulo \(p\). It commutes with extraction of \(p\)-th powers, and translation by a field element preserves the Laurent rule. To see the latter, write \(u=t-h\), group by powers of \(u^p\), and expand \((t-h)^i\) for \(0\le i<p\); only \(i=p-1\) contributes a \(t^{p-1}\) monomial, with coefficient one. This works at both poles \(h=\pm5\).

Apply the local rule to the unique partial fractions at \(\pm5\) and the polynomial part. Ordinary integration of monomials of degree \(lp-1\) divides by \(lp\), and those are the only terms contributing after multiplying the rational part by \(p\) and reducing it. For polynomial terms \(0<lp\le D\), hence \(l\) is a unit modulo \(p\). For higher-pole terms, use \(l<0\) and \(|lp|\le C\le D\); simple poles have been removed in computing the rational part on both sides. At either endpoint the power \((w-h)^{lp}\) is the Frobenius of \((w-h)^l\) for \(h=\pm5\), and likewise for \(\bar w\) and for the polynomial part. Translating the polynomial part, if desired, costs no denominator. Consequently the reduced Gaussian endpoint difference of the \(p\)-multiplied primitive equals the Frobenius of the log-free primitive of \(C_p(R_jdt)\). The factor \(i\) outside the integral supplies the sign \(i/i^p=(-1)^{(p-1)/2}\). Independently the coefficients \(r\) are rational, so Frobenius fixes their reduced values.

Finally extract the \(p\)-th powers of \(y^{A_1}Q^{B_1}/(25-y)^{C_1+1}\). Applying \(C_p\) to the remaining \(5 y^{a+j}H(y)dt\) keeps the monomial of exponent \((p-1)/2+sp\) in \(y\), and yields \(5h_{(p-1)/2+sp-a-j}y^s dt\). The degree in \(y\) is at most \(4p-2\), so \(s\le3\). In each surviving summand, the pole order in the primitive is at most \(C_1<p\); its polynomial-part maximal primitive degree is also below \(p\). Indeed \(s\le(a+j+2b+p-1-c-(p-1)/2)/p\) for surviving terms, so
\[
 2(A_1+s+2B_1-C_1)-1\le (2(A+j+2B-C)-1)/p\le(D-1)/p<p .
\]
Endpoint units exclude \(p\mid10\). Each lower-index \(r\) in the sum is therefore \(p\)-integral when its coefficient is nonzero. This proves the formula, which the verifier checks against exact rational primitives including the sign for both residue classes of odd primes modulo four. Isolated extra deletions do not supply a positive asymptotic prime-saving rate.
