# A reciprocal scalar integral for ln 3 and its prime-deletion barrier

Set $u=4-x-3/x$, $A=4-\sqrt{12}$, $B=4+\sqrt{12}$. Consider $\int_1^3 N(x)\,dx/x$ with the reciprocal Laurent polynomial
\[
 N(x)=(x-3/x)^h\prod_i P_i(u)^{e_i},
 \qquad D=h+\sum_i e_i \deg P_i ,
\]
where $h$ is an even nonnegative integer, $e_i$ are nonnegative integers, and the $P_i$ are nonconstant integer polynomials having all roots in $[0,A]$. Include arbitrary repeated and uniformly scattered auxiliary roots. The physical uniform estimate uses $T=\max_{1\le x\le3}|N(x)|$. The coefficient of $\ln3$ is the actual Laurent constant term $a_0$. Suppose the least common multiple through $D$ is cleared and a divisor $\Phi$ formed from the prime deletion below is removed. Then for $D\ge2^{150}$, $C=\operatorname{lcm}(1,\ldots,D)/\Phi$ satisfies
\[
 \log(C|a_0|)+6.915\log(CT)>0.0003D.
\]
Thus this scalar model cannot certify even linear exponent 6.915 using the stated uniform estimate. The theorem also holds if every prime $p\le h$ is removed once, without requiring the deletion test to pass. Additional joint coefficient cancellations are outside this obstruction.

**Exact deletion.** Write $N=\sum a_jx^j$. Invariance under $x\mapsto3/x$ gives $a_{-j}=3^j a_j$. The rational part of the integral is $\sum_{j=1}^D 2a_j(3^j-1)/j$. For a prime $p>3$, $p^2>D$, split each exponent, including $h$, into its quotient and remainder modulo $p$. Frobenius factors $N\bmod p$ as $G(x^p)H(x)$. If $\lfloor h/p\rfloor$ is odd and
\[
 (h\bmod p)+\sum_i(\deg P_i)(e_i\bmod p)<p,
\]
then the Laurent support of $H$ lies strictly between $-p$ and $p$. The residual $x-3/x$ exponent is odd, so $H(3/x)=-H(x)$, giving its constant term zero in the odd-characteristic field. All $a_{jp}$ are zero modulo $p$. This deletes $p$ from the lcm in both coefficients. Every such $p$ is at most $h$.

**A lower bound for every weight choice.** On the real interval $[1,3]$, $u$ covers $[0,A]$. On $|x|=\sqrt3$, $u=4-2\sqrt3\cos\theta$ covers $[A,B]$. Moreover $(x-3/x)^2=(u-A)(u-B)$. Thus the Laurent constant term is the angular mean, over the latter interval, of a function of constant sign. Denote by $F(u)$ its absolute magnitude. Put $l=.061$, $s=.535$, and $V=7.205$. The physical $\log T$ is at least the angular mean of $\log F$ on $[l,s]$. On $[V,V+1/(100D)]$, all physical roots are separated by more than 6 from the interval and $B-u>1/5$, so $|(\log F)'|\le 3D$. The arcsine density $1/(\pi\sqrt{(u-A)(B-u)})$ is at least $1/(4\pi)$ there. Therefore
\[
 \log|a_0|\ge \log F(V)-1-\log(400\pi D).
\]

The angular mean $p(z)$ of $\log|u-z|$ on $[l,s]$ is at least $\log((s-l)/4)$ for every real $z$; outside that interval it equals $\log((\sqrt{|z-l|}+\sqrt{|z-s|})^2/4)$. This follows by factoring $u-z$ on the unit circle and using the power series of $\log(1-v)$ at $|v|<1$, or the ordinary arcsine potential formula. Factor each auxiliary polynomial in $u$ into a power of $u$ and an integer polynomial with nonzero constant term. A degree-$j$ such polynomial has leading coefficient of magnitude at least $A^{-j}$ because the absolute constant is an integer at least one. At $V$ its other factor per root is at least $V-A$.

For $\mu=6.915$, assign the nominal clearing charge $D-h$. Summing $\mu$ times the physical mean and the coefficient sample, plus $(1+\mu)(D-h)$, splits into the following lower contributions per unit of degree:
\[
\begin{aligned}
 &(1+\mu)(1-\log A)+\mu\log((s-l)/4)+\log(V-A)
 & &\text{for a nonzero-root auxiliary},\\
 &1+\mu+\mu p(0)+\log V
 &&\text{for the root }0,\\
 &\tfrac12\{\mu[p(A)+p(B)]+\log((V-A)(B-V))\}
 &&\text{for the anti-reciprocal factor}.
\end{aligned}
\]
Integer quadrature-free enclosures in reciprocal.py put these above $.00134231,.00181286,.00824729$ respectively. To replace the nominal charge by the true one, Table 8 of Broadbent et al. at $\log D\ge100$ and their Corollary 2.1 for $\theta(h)$ give $\log C\ge D-h-10^{-5}D$. The coefficient localization costs less than $10^{-6}D$. These errors leave the displayed strict bound. Independent exact checks at $1\le n\le8$ use $h=2n$ and the factor $u^{6n}$. Eight actual prime deletions and both quadratures at $n=1,2$ pass.
