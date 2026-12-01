# The two direct Mellin ports for the logarithm of 3

Use natural logarithms. Fix integers $a_i\ge1$, $b_i\ge0$, $s_i=a_i+b_i$, $d=\sum_i s_i$, and $c_n(r)=\prod_i\binom{r+b_i n}{s_i n}$. Write $h$ for the number of factors. The following obstructions apply even with an arbitrary intercept in the proposed irrationality inequality.

## An actual denominator, independent of the contour estimate

Put $A_n=\sum_{r\ge0}c_n(r)3^{-r}$ and $v=v_2(d!/\prod_i s_i!)$. For $n=2^t$ with
\[
 t\ge 1+\operatorname{bitlength}(v)+v_2(d)+2v
\]
the exact reduced denominator of $A_n$ is $2^{dn+1-v}$. For $v=0$ the result holds at every $n=2^t$; take $\operatorname{bitlength}(0)=0$.

To prove this, put $l_i=s_i n$, $D=dn$, and write $c_n(r)=\sum_{k=0}^D B_k\binom{r}{k}$. Finite differences give $B_k\in\mathbb Z$. Summing each binomial generating series at $1/3$ yields
\[
 2^{D+1} A_n=3\sum_{j=0}^D 2^j B_{D-j}.
\]
Leading coefficients give $B_D=D!/\prod l_i!$. The valuation formula $v_2(s!)=s-\operatorname{popcount}(s)$ follows by summing $\lfloor s/2^i\rfloor$. Since multiplying by $2^t$ preserves the digit sum, $v_2(B_D)=v$.

For $1\le j\le v$ we show $v_2(B_{D-j})>v$. To count its terms, choose $t_i$ objects from the $b_i n$ special objects in row $i$ and $l_i-t_i$ from a common set of $r$ ordinary objects. Classify by the union of ordinary objects, of size $D-j$. For every subset $S$ of at least two row labels let $u_S$ be the number of objects used by exactly those rows. Then $j=\sum_i t_i+\sum_S(|S|-1)u_S$. Put $h_i=t_i+\sum_{S\ni i}u_S\le j$. Assigning the $D-j$ labels to their singleton and multiple-use classes shows that the contribution to $B_{D-j}/B_D$ is
\[
 \frac{\prod_i\binom{b_i n}{t_i}(l_i)_{\underline{h_i}}}
 {(D)_{\underline j}\prod_S u_S!}.
\]
A term with a zero binomial contributes nothing. For $0<e\le j<2^t$ the valuation of $(kn)_{\underline e}$ is $t+v_2(k)+v_2((e-1)!)$, as $v_2(kn-i)=v_2(i)$ for $0<i<2^t$. For $t_i>0$, $v_2\binom{b_i n}{t_i}\ge t-\lfloor\log_2 v\rfloor$, by taking the factor $b_i n/t_i$ out of the binomial. If $u_S>0$ at least two $h_i$ are positive. Otherwise $j>0$ forces at least one positive $t_i$ and its corresponding $h_i>0$. Thus the numerator valuation is at least $2t-\lfloor\log_2 v\rfloor$. The denominator valuation is at most $t+v_2(d)+2v$ because $\sum_Su_S\le j$. The chosen $t$ gives each contributing quotient positive valuation. This proves the claim. For $j>v$, already $2^jB_{D-j}\equiv0\bmod2^{v+1}$. The leading term therefore determines the valuation exactly. In particular eliminating a positive fraction of the degree-dependent power of two, uniformly in $n$, is impossible even using cancellation in the entire Newton sum.

## The 9,289-profile direct contour certificate

In this section both tuples are nondecreasing, $b_1=0$, and the gcd of their entries is one. The box $(h,\max a_i,\max b_i)$ is respectively $(3,9,5),(4,7,3),(5,5,2)$. There are 3,312, 4,119 and 1,858 profiles. On **every** straddling vertical line $0\le R\le\min a_i$, the absolute-value Mellin estimate with the usual lcm, permutation deletion and negative zeros has positive exponential log-cost. The certified lower bounds on log-cost divided by $dn$ are respectively $.05350$, $.09826$, $.29383$. These numbers concern the profile used in the estimate. They do not give a lower bound on a signed contour integral.

Here is the exact optimization problem bounded. For $y>0$ put
\[
 p_y(z)=\tfrac12 z\log(z^2+y^2)+y\arctan(z/y),\quad
 G(R,y)=-R\log3-2\pi y+
 \sum_i[p_y(R+b_i)+p_y(a_i-R)-s_i\log s_i].
\]
The normalized envelope of the Mellin integrand on the scaled half-integer line is $\sup_{y>0}G(R,y)$. This follows by taking log moduli of the $s_i n$ consecutive factorial factors (Riemann sums of $\log|z+iy|$), $\log((s_i n)!)/n=s_i\log(s_i n)-s_i+o(1)$ by the monotone integral comparison, and the exponential rate $-2\pi y$ of the double sine pole. For each fixed test $y>0$ all Riemann-sum errors here are uniform on the bounded $R$-interval. No asymptotic estimate of the oscillatory integral is invoked.

For integer $n\ge2^{190}$ let $l=\max s_i$. Write
\[
 C_n=\frac{2^{dn+1}}{3^{b_{h-1}n+1}}
       \frac{\operatorname{lcm}(1,\ldots,ln)}{\Delta_n}.
\]
Here $ln$ in the lcm upper endpoint means $l$ times $n$. At each prime the exponent in $\Delta_n$ is the maximum over re-pairings $\sigma$ of the valuation of $\prod_i((a_i+b_{\sigma(i)})n)!/\prod_i(s_i n)!$. These exponents are nonnegative. To see why the multiplier works for the two rational sequences, the numerator falling products in a re-pairing are identical by multiset union of the intervals $[1-a_i n,b_{\sigma(i)}n]$, all containing zero. The binomials and the lcm times the derivative of their product take integer values at every integer. Indeed the derivative of one binomial comes from multiplying its generating function by $\log(1+t)$ and each denominator divides the lcm. Hence the lcm divided by $\Delta_n$ makes both polynomials integer-valued. Each polynomial vanishes at $-1,\ldots,-b_{h-1}n$ because at least two binomials vanish there. For any such integer-valued polynomial $f$ of degree at most $D$, $(1-x)^{D+1}\sum_{r\ge0}f(r)x^r$ is an integer polynomial of degree at most $D-b_{h-1}n$: outside the unit disk its series is $-(1-x)^{D+1}\sum_{r<0}f(r)x^r$, by applying $f(x\,d/dx)$ to the two geometric expansions. Evaluation at $1/3$ gives the stated normalizer. Higher jets of any fixed order can add constant endpoint powers.

For each re-pairing let $\phi(s)$ be the maximum, over the permutations, of $\sum_i\lfloor(a_i+b_{\sigma(i)})s\rfloor-\sum_i\lfloor s_i s\rfloor$. It is a step function of $\{s\}$ in $[0,h-1]$. The sorted pairing ensures all involved factorial lengths are at most $ln$. At $p>\sqrt{ln}$, the valuation gain is exactly $\phi(n/p)$. At smaller primes, the maximum after summing powers is at most the sum of the maxima per power. Their entire contribution to $\log\Delta_n$ is at most $(h-1)\sqrt{ln}\log(ln)$, less than $n/2^{30}$ for $n\ge2^{190}$ in these boxes (the ratio decreases). For the larger primes write the fractional-part intervals as $[x,y)$, cut at every $i/j$ with $1\le j\le l$. On the first interval $\phi=0$. For block $0\le k<1024$, the contribution per unit value of $\phi$ divided by $n$ is at most
\[
 (1+10^{-5})/(k+x)-(1-10^{-5})/(k+y).
\]
Indeed $\theta(w)/w\in[1-10^{-5},1+10^{-5}]$ at every endpoint $w\ge2^{150}$. Broadbent et al., arXiv:2002.11068v2, Table 8, printed p. 26, gives $|\psi(w)-w|/w\le2.453\cdot10^{-12}$ at $\log w\ge100$. Corollary 2.1, printed p. 4, gives $\theta(w)\le(1+1.93378\cdot10^{-8})w$; summing the higher prime powers yields $\psi(w)-\theta(w)\le 2\sqrt w\log_2 w$. These two estimates prove the stated endpoint envelope. The remaining primes $p\le n/1024$ contribute at most $(h-1)(1+10^{-5})n/1024$ apart from the small-prime terms already covered. The lcm costs at least $(1-10^{-5})ln$ in natural log. The extra constant $\log(2/3)$ in $C_n$ costs less than one fixed-point unit per $n$. These inequalities supply the lower bound on $\log C_n/n$ in profile_barrier.py.

Finally $G_{RR}=\sum_i[(R+b_i)/((R+b_i)^2+y^2)+(a_i-R)/((a_i-R)^2+y^2)]\ge0$ on the whole permitted interval. For a test pair $R_0,y$, the tangent at $R_0$ therefore gives the uniform lower bound $G(R_0,y)+\min(-R_0G_R,(\min a_i-R_0)G_R)$. Spectral sampling is unnecessary. The code takes the best such lower bound over $8R_0=0,\ldots,8\min a_i$, $8y=1,\ldots,47$ and adds the arithmetic cost above. The minima over the entire catalog are recorded in profile_barrier.out.

For the arithmetic audit, features are scaled in units $1/Q$, $Q=2^{30}$. Elementary $\log$ calls reduce to $2\operatorname{atanh}z$ at $0\le z\le1/3$; use 40 terms. Arctangents reduce by reciprocal and the angle-addition formula to $|z|\le1/2$; use 52 terms. Machin's identity supplies $\pi$. At working scale $S=2^{80}$ the initial truncation is below $1/S$. Each of the at most 104 multiplications in the power recursion increases absolute error by at most $3/S$ since all operands are of modulus at most one. Rounding, summation and the geometric tails cost less than $2^{20}/S$ per reduced function, including the elementary reductions (the bounded logarithm range needs fewer than 17 shifts). Thus every logarithm, log-hypotenuse and arctangent in the scaled profile is within two units of its true $Q$-scaled value; the same allowance applies to $\pi$. The calculation forms $8QG$ and subtracts 65,536 units. This covers $2(72+2\cdot47)$ units for the stand-alone terms, $2\cdot10(112+47)$ for the primitive terms, $2\cdot8\cdot70$ for the $s_i\log s_i$ terms, and at most $72(2+10\cdot2)$ for the tangent. Profile entries stay below $2^{47}$, well inside signed 64-bit integers. Prime endpoint ceiling divisions use unbounded integers; dot products are under $2^{41}$. The results are inequalities for the continuous absolute-value envelope, uniform over every real line position in this class, with the directed clearing bound valid for all the specified large $n$.

## The half-integer pole

The correct expansion is $\log3=\sum_{r\ge0}4^{-r}/(2r+1)$, by the atanh series at $1/2$. Consider $I_n=\sum_{r\ge0}c_n(r)4^{-r}/(2r+1)$. Polynomial division gives its logarithmic coefficient $A=c_n(-1/2)$ and its rational part as the sum at $1/4$ of the polynomial $(c_n(r)-A)/(2r+1)$. Each half-integer falling numerator is a product of odd integers divided by $2^{s_i n}$; Legendre's formula therefore gives exactly
\[
 v_2(A)=-2dn+\sum_i\operatorname{popcount}(s_i n).
\]
Its denominator has no odd prime factor: the coefficient of $t^{s_i n}$ in $(1+t)^{b_i n}(1+t)^{-1/2}$ has power-of-two denominator by the central-binomial expansion. Every **positive integer clearing multiplier** must therefore be at least $4^{dn}/2^{\sum_i\operatorname{popcount}(s_i n)}$. At $r=n\max a_i$ each binomial in $c_n(r)$ is a positive integer. All terms are nonnegative, so $I_n\ge4^{-n\max a_i}/(2n\max a_i+1)$. Since $d>\max a_i$ for two or more positive factors, every such integer-cleared form grows exponentially. This is a statement about the actual integral and every integer multiplier making its logarithm coefficient integral; allowing division by a joint odd content or a different signed auxiliary can change the argument. The familiar permutation/LCM multiplier is rational when a deletion exceeds its lcm contribution, so its odd valued part has to be checked separately before applying an integer-multiplier conclusion.

## Combining separate Marcovecchio–Viola specializations

Marcovecchio and Viola, *Irrationality and nonquadraticity measures for logarithms of algebraic numbers*, J. Aust. Math. Soc. 92 (2012), pp. 237–267, DOI 10.1017/S1446788712000274, Eq. (1.2), gives $P(x)\log(1/x)-Q(x)$ at $0<x<1$. Thus its $x=1/3$ logarithm is $\log3$, and the $x=1/4$ logarithm is $\log4$. For the two separate positive logs in $2\log(3/2)+\log(4/3)=\log3$ choose $x=2/3$ and $3/4$. Directly cross-multiplying their independently bounded forms has a general obstruction. If an integer two-column family has two independent rows $(Q,P)$ at each index, with uniform bounds $|Q|\le\exp(Gn+o(n))$ and $|I=Q\alpha-P|\le\exp(-En+o(n))$, then $1\le|\det|\le 2\exp((G-E)n+o(n))$ implies $E\le G$. For the cross-multiplied error, the triangle bound uses the two estimates $|Q_1 I_2|$ and $|Q_2 I_1|$. Exponential decay by those bounds demands both $G_1 n_1<E_2 n_2$ and $G_2 n_2<E_1 n_1$, with a strict proportional margin. Their product is impossible. This leaves open joint denominators, cancellation across the sum, or separate estimates tailored to specially selected dependent rows.

The implementation tests the three minimizing profiles by independent exact rational primitive calculations at $n=1,\ldots,8$ and by direct contour or real-integral quadrature at $n=1,2$ (110 digits). No improved scalar or inhomogeneous logarithmic exponent follows from these constructions.

**Explicit vertical-line error for the modulus comparison.** In the displayed grid test $y\ge1/8$. On each of the $s_i n$ numerator subintervals the derivative of $\log|z+iy|$ in $z$ has magnitude at most $1/(2y)\le4$. Replacing the right sample by $n$ times its integral costs at most $4/n$ per subinterval. The upper factorial comparison $\log(N!)\le N\log N-N+1+\log N$ follows by monotone integration. Also $|\sin\pi(nR+iny)|\le e^{\pi ny}$. Thus, up to the constant $\pi^2>1$, the actual Mellin integrand's log modulus at the selected ordinate is at least $nG(R,y)-4d-h(1+\log(ln))$. At $n\ge2^{190}$ the entire overhead divided by $nd$ is less than $10^{-12}$. For example, the rounded thresholds $.0534,.0982,.2937$ obstruct uniform decay of the actual cleared modulus there, using no asymptotic integration estimate.

## A real-interval finite-index rank lemma

Let $s=x(S-x)$, $t=(x-S/2)^2$, and $N(t)$ be a nonzero real polynomial of degree $D\ge n$ whose roots belong to $[0,b]$, $b<(S/2)^2$. Consider $N(t)dx/s^{n+1}$ on two consecutive intervals to the right of the center; suppose its sign is constant and it has positive absolute integral on each. The three rows obtained by multiplying by $1,t,t^2$, with columns equal to the two integrals and the residue at $x=0$, have rank three at every such index. A nonzero polynomial $P$ of degree two or less killing both interval functionals must have a sign change in the interior of each $t$-interval. It therefore has degree two and exactly one real root in each, both below $(S/2)^2$. For $S=70$, $b=49$ these intervals are $[0,25]$ and $[25,49]$. More generally require throughout that both integration intervals in $t$ belong to $[0,b]$.

To compute the residue of $PN$, write $z=x/(S-x)$, put $c=S/2$, and set $D'=\deg(PN)=D+2$. Apart from a nonzero constant the residue is
\[
 [z^n](1+z)^{2n-2D'}\prod_{r}\big[(c^2-r)(1+z^2)-2(c^2+r)z\big].
\]
This follows from $t=c^2(1-z)^2/(1+z)^2$, $s=S^2z/(1+z)^2$, and $dx=S\,dz/(1+z)^2$. At $z=-v$ every numerator quadratic has positive coefficients and the denominator series has nonnegative coefficients. Consequently the coefficient of degree $n\le D'$ is strictly positive up to the global sign. No such $P$ can kill the residue column. Subtracting logarithms times this column from the interval columns preserves rank. The argument extends to $k$ ordered intervals and the rows $1,t,\ldots,t^k$ under the identical sign and root conditions. The explicit arithmetic clearing for the added moments must still be checked independently.

### Half-pole obstruction allowing arbitrary common-factor division

For the half-pole moment $I_n$, let $A=c_n(-1/2)$ be its nonzero log coefficient. Any positive rational normalizer $C$ making that coefficient integral obeys $CI_n\ge I_n/|A|$. In fact this latter ratio grows exponentially on 9,283 of the 9,289 catalogued profiles. For $s_i=a_i+b_i$ the elementary identities for half-factorials and the bound $\binom{2k}k\le4^k$ give
\[
 \left|\binom{b_i n-1/2}{s_i n}\right|
 =\frac{\binom{2a_i n}{a_i n}\binom{2b_i n}{b_i n}}{4^{s_i n}\binom{s_i n}{a_i n}}
 \le\binom{s_i n}{a_i n}^{-1}.
\]
Choose any integer $R\ge\max a_i$ and retain the one positive series term at $r=Rn$. Apply $\binom{N}{k}\ge\exp(NH(k/N))/(N+1)$ to the two factors $\binom{(R+b_i)n}{s_i n}\binom{s_i n}{a_i n}$ for every $i$; this inequality follows since the binomial distribution with mean $k$ has its mode at $k$. Writing $L(v)=v\ln v$, $L(0)=0$, gives
\[
 \frac{I_n}{|A|}\ge \frac{\exp(n[\sum_i(L(R+b_i)-L(R-a_i)-L(b_i)-L(a_i))-R\ln4])}{(2Rn+1)\prod_i (((R+b_i)n+1)(s_i n+1))}.
\]
The exact log intervals in `half_ratio.py` test $R\le70$. Positive exponents occur on 3,306, 4,119 and 1,858 profiles respectively. The verified exponent divided by $d$ exceeds .03292, .20140 and .69599 in the respective catalogues. `logq` has error at most two units of $2^{-30}$; the deduction of 10,000 units covers the sum of these errors even at $h=5$, $R=70$. All intermediate integers have absolute value less than $2^{50}$. The other six profiles have $b_i=0$ throughout. No arbitrary-rational-normalizer exclusion is asserted for them.
