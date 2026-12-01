# An effective form of Marcovecchio’s logarithm-of-two exponent

For every integer $p$ and $q\ge1$ the following bound holds:
$$
 |q\log 2-p|>2^{-2^{195}}q^{-2.57455391}.
$$
The same prefactor works at exponent $2.574553903$. The limiting constant of Marcovecchio’s published parameter choice is approximately $3.574553902525824$ in the irrationality-measure convention. This result supplies an all-denominator constant for that construction. It does not improve its limiting exponent. We use a single complex Mellin integral, three derivatives at the same integer index, and the three prime-selection intervals of that parameter choice. The proof below does not use an asymptotic saddle theorem.

**1. Two rational sequences.** Fix $n\ge1$, let $(a,b)=(3,0),(4,1),(5,2)$, and put
$$
 c(s)=\prod_{(a,b)} {s+bn\choose(a+b)n},\qquad f_j(s)=s^j c(s)\quad(0\le j\le2).
$$
Binomials here are falling-factorial polynomials. Set
$A_j=\sum_{r\ge0} f_j(r)2^{-r}$, $B_j=\sum_{r\ge0} f'_j(r)2^{-r}$,
and $I_j=A_j\log 2-B_j$. These sums converge and are rational except for $I_j$.

**2. A determinant at each index.** For $0<x<1$, apply the operator
$$
 \mathcal L=Q(E)-xP(E+1),\quad E=x\,d/dx,\quad
 Q(s)=\prod_a(s-an),\quad P(s)=\prod_b(s+bn)
$$
to $V_\lambda(x)=\sum_{r\ge0} c(r+\lambda)x^{r+\lambda}$. Termwise manipulations on compact subsets are justified by polynomial growth. The identity
$Q(s)c(s)=P(s)c(s-1)$ leaves just $Q(\lambda)c(\lambda)x^\lambda$.
At $s=0$, $c(s)$ has a triple zero. Thus $V_0$ and $-\partial_\lambda V_\lambda|_0$ solve the same third-order differential equation. They are linearly independent: the second is $-V_0(x)\log x$ plus a rational function, and $V_0$ is a nonzero rational function. Rationality follows by applying polynomials in $E$ to $1/(1-x)$; the logarithm is not rational, for instance its derivative has a simple pole of nonzero residue. At $x=1/2$, the leading ordinary derivative has coefficient $x^3(1-x)\ne0$. Ordinary uniqueness implies the two columns of their $E^j$-values, $j=0,1,2$, have rank two. Those columns are $(A_j)$ and $(I_j)$, since $E^j V_\lambda=\sum f_j(r+\lambda)x^{r+\lambda}$. Consequently at least one $pA_j-qB_j\ne0$ for every $q\ge1$. This argument applies at every single $n$.

**3. Prime deletion and the power of two.** Write $L=\operatorname{lcm}(1,\ldots,7n)$, and
$$
 \Omega=[1/6,3/7)\cup[1/2,5/7)\cup[3/4,6/7),\quad
 D=\prod_{p^2>7n,\ \{n/p\}\in\Omega}p,\qquad C_n=L/(2^nD).
$$
We prove $C_n A_j,C_n B_j\in\mathbb Z$. For a permutation $\sigma$ of the right endpoints $0,1,2$, re-pair the three left endpoints $a=3,4,5$ with $b_\sigma$. The multiset union of the three integer intervals $[1-an,b_\sigma n]$ is unchanged, because all intervals contain zero. Thus $c(s)$ is the product of the three newly paired binomials times $v=\prod ((a+b_\sigma)n)!/\prod ((a+b)n)!$. At every integer a binomial polynomial has integral value, including at negative integers. Its derivative at an integer is a sum of terms $ (-1)^{u-1}{s+bn\choose h-u}/u$, $1\le u\le h$, by taking the coefficient of $t^h$ in $ (1+t)^{s+bn}\log(1+t)$. The product rule shows $L$ clears the derivative of every re-pairing. It also clears evaluations and derivatives after multiplying by $s^j$.

For $p^2>7n$ the $p$-valuation of $v$ is exactly the difference of the sums of the three floors $\lfloor(a+b_\sigma)n/p\rfloor$ and $\lfloor(a+b)n/p\rfloor$. This follows by counting the multiples of $p$ in each factorial; there are no multiples of $p^2$. The difference depends only on the fractional part of $n/p$. Its maximum over the six permutations is 1 on $\Omega$ and zero elsewhere. To verify the finite identity, partition $[0,1)$ at each $i/h, 3\le h\le7$, and evaluate each floor both at each left endpoint and at the interval midpoint, as in the script. For each prime in $D$ choose its maximizing permutation. This proves that $(L/D) f_j(r)$ and $(L/D) f'_j(r)$ are integral for every integer $r$, since at the other primes multiplication by $L$ already suffices.

Both polynomials vanish at $r=-1,\ldots,-n$, since at least two binomials vanish there. If $F(r)$ is an integer-valued polynomial of degree $d$ with these zeros, its power series $W(x)=\sum_{r\ge0}F(r)x^r$ has denominator $(1-x)^{d+1}$ and integral numerator. This follows by applying the $d+1$st difference, or by expanding in binomial polynomials. Outside the unit disk the same rational function is $-\sum_{r<0}F(r)x^r$, by applying $F(E)$ to the two expansions of $1/(1-x)$. Hence its numerator has degree at most $d-n$, and $W(1/2)$ is divisible by $2^{n+1}$. Applying this to the two integer-valued polynomials proves the claimed integrality, with even an extra factor of two.

**4. Finite archimedean estimates, valid for every $n\ge1$.** We prove
$$
 |I_j| < 2^{32}(1+8n)^{21} e^{-9.6168819473 n},\qquad
 |A_j| < 2^{22}(1+n)^3e^{20.070258138 n}.
$$
For $A_j$ use positive terms at $r\ge5n$, with all earlier terms zero. Let $U=23.2676696705943$ and $t_{ab}=(a+b)/(U-a)$. Then $\prod(1+t_{ab})<2$. The binomial inequality $ {r+bn\choose(a+b)n} t^{(a+b)n}\le(1+t)^{r+bn}$ bounds each $c(r)2^{-r}$ by $\exp(n\sum[b\log(1+t_{ab})-(a+b)\log t_{ab}])$, whose rate is less than 20.070258138. Above $100n$ the ratio of consecutive unweighted terms is at most $\tfrac12\prod(100+b)/(100-a)<3/4$. For $j\le2$ the sum through $100n$ carries multiplier at most $(100n+1)^3$, and its tail at most $\sum_{k\ge0}(100n+k)^2(3/4)^k<2^{17}(1+n)^2$. These imply the bound.

For $I_j$ use the integral
$$
 I_j=\frac{1}{2\pi i}\int_{Z-i\infty}^{Z+i\infty}
    f_j(s)\,2^{-s}\,\frac{\pi^2}{\sin^2\pi s}\,ds,\qquad Z=\lfloor nR\rfloor+1/2,\quad R=1.866165164702872.
$$
To prove the identity start at $-1/2$, close to the right with clockwise rectangles, and sum the negatives of the residues. The horizontal tails vanish by exponential sine decay and the right vertical tail vanishes as its half-integer real part tends to infinity. Up to $Z$ the apparent poles at nonnegative integers are removed by the triple roots of $c$.

Let $u=|\Im s|$, $Y=(u+1)/n$. For one falling factorial its log absolute numerator is at most
$$
 n(a+b)\log n + n\int_{R-a}^{R+b}\log|v+iY|\,dv
 +6\log(1+8n).
$$
Indeed replace $u$ by $u+1$. Compare each sample at $Z+j$ with the integral over $nR+[j-1,j]$. Their difference is bounded by the variation on $nR+[j-3/2,j+1/2]$. These intervals overlap at most three times up to endpoints, and the total variation of $\log|v+i(u+1)|$ on their union is at most $2\log(1+8n)$, by monotonicity on each side of zero. For the denominator use $\log(h!)\ge h\log h-h$ from integration. The profile after including $2^{-Z}$ and the sine kernel is
$$
 \Phi(y)=-R\log2-2\pi y+\sum_{a,b}\left[\int_{R-a}^{R+b}\log|v+iy|\,dv-(a+b)(\log(a+b)-1)\right].
$$
For $y>0$, $\Phi'(y)=\sum_{a,b}[\arctan((R+b)/y)+\arctan((a-R)/y)]-2\pi$. Every argument numerator is positive. The derivative decreases strictly from $\pi$ to $-2\pi$. The script certifies $\Phi'(16)<-1$ and, by the tangent at $y_*=1.294140012477937$, $\max_{y\ge0}\Phi(y)<-9.6168819473$. On $[0,16]$ the tangent costs at most $16|\Phi'(y_*)|$. The primitive used is $v\log|v+iy|-v+y\arctan(v/y)$. The exact rational Sturm test also isolates both positive roots of $\Im\prod_{d}(y+id)=0$ where $d\in\{R+b,a-R\}$; the smaller is the unique stationary point of the profile, and the larger corresponds to angle sum $\pi$.

Since $|\sin\pi(Z+iu)|^{-2}\le4 e^{-2\pi u}$, the factors omitted in taking the profile are bounded by $4\pi\sqrt2 e^{2\pi}(1+8n)^{18}$ after integrating over $u\ge0$ and combining the two halves. For $0\le u\le16n$, $ |Z+iu|^j\le (20n)^2$. Beyond $16n$ the profile contributes at most an extra $e^{-(u-16n)}$. Thus the remaining integral multiplier is at most $16n(20n)^2+\int_0^\infty(20n+v)^2 e^{-v}\,dv<2^{14}(1+n)^3$. This gives the stated bound with $2^{32}$.

**5. Explicit prime sums.** Broadbent, Kadiri, Lumley, Ng and Wilk, arXiv:2002.11068v2, Appendix B Table 8, p. 26, and Appendix A, bound $|\psi(x)-x|/x\le2.453\cdot10^{-12}$ for $x\ge e^{100}$; the printed later rows only decrease. Their Corollary 2.1, p. 4, gives $\theta(x)\le(1+1.93378\cdot10^{-8})x$ for all $x\ge0$. Thus $0\le\psi(x)-\theta(x)\le2\sqrt{x}\log_2 x$ by summing the higher powers, and $|\theta(x)-x|/x<4\cdot10^{-12}$ for $x\ge2^{150}$.

Fix $n\ge2^{190}$, $T=2^{36}$, $J=2^{17}$, and $\epsilon=4\cdot 10^{-12}$. For each $[a,b)\subset\Omega$ and $0\le h<T$, primes in $ (n/(h+b),n/(h+a)]$ are admissible, exceed $\sqrt{7n}$, and both endpoints exceed $2^{150}$. These intervals are pairwise disjoint. Subtracting the two explicit prime bounds and summing gives $\log D/n$ at least the sum of $1/(h+a)-1/(h+b)$, less the total endpoint error. The error is at most $\epsilon(\sum (1/a+1/b)+6(1+\log T))$, by the elementary harmonic bound. Sum the first $J$ differences individually, rounding down on the grid $10^{-22}\mathbb Z$. For $J\le h<T$, replace each difference by $(b-a)/(h+b)^2$, then compare with its integral from $J$ to $T$. The resulting exact lower bound exceeds 4.99510233510. Thus $\log C_n/n\le 7(1+2.453\cdot10^{-12})-\log D/n-\log 2$. This step is where the prime distribution enters. All finite constants are checked by rational enclosures of logarithms, arctangents and $\pi$.

**6. All denominators.** Let $G$ be the preceding upper bound for $\log C_n/n$ with the verifier’s exact lower sum, $E=9.6168819473-G-10^{-10}$, $F=20.070258138+G+10^{-10}$. At $n\ge2^{190}$ both archimedean polynomial overheads divided by $n$ are smaller than $10^{-10}$, since $\log(1+8n)/n$ decreases. Hence $|C_n I_j|<e^{-En}, |C_n A_j|<e^{Fn}$, and $F/E<2.574553903, E>8$. Take $n=2^{190}+\lceil\log(2q)/E\rceil$. By section 2 choose a row with $C_n(pA_j-qB_j)\in\mathbb Z\setminus\{0\}$. Its size is at most $|C_n A_j||p-q\log2|+q|C_n I_j|$, and the second term is below $1/2$. It follows that $|p-q\log2|>\tfrac12e^{-Fn}\ge 2^{-2^{195}}q^{-2.574553903}$; the constant follows from $F/\log2<32$ with the numerical slack checked by the script. This also proves the buffered exponent in the headline.

**Audit and attribution.** The script verifies all six prime selections also on endpoints, exact cleared derivative pairs for $n=1,\ldots,10$, nonvanishing there, and an independent Mellin quadrature at $n=1$ with relative error below $10^{-105}$. Marcovecchio, *The Rhin–Viola method for log 2*, Acta Arith. 139 (2009), Theorem 1.1 and pp. 180–181, supplies the parameter precedent, the same three prime intervals and the limiting exponent. No 2D saddle approximation or prime-deletion conclusion from that paper is required in this proof.

**Parameter search (numerical).** An optional search over 5,636 admissible profiles of three through six binomial factors returned the same three-factor choice. The best numerical exponents at the four orders, within the indicated parameter ranges and with the required angle sum, were 3.574553903, 3.939067285, 6.489064051 and 8.663197146. The search script records the ranges. Those values are comparisons among tested profiles, not an optimality theorem.
