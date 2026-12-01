# Sharp large-height companion for the three-factor logarithmic form

For all integers $w,u,v$ with $H=\max(|u|,|v|)\ge1$,
\[
 |w+u\log 2+v\log 3|>2^{-2^{220}}H^{-4.052931483266}.
\]
Taking $u=0,v=q$ gives the effective irrationality exponent $5.052931483266$ for $\log 3$. The three-moment integrals, their independence and the arithmetic normalization are given in `logdel/Proof.md`.

Put $B=27$, $J=8192$, $T=2^{60}$ and $N_0=2^{216}$. For an admissible chamber $[l,r)$ of $N/p$ modulo $B$, the ideal mass per unit $N$ from periods $0\le h<T$ is the sum of $1/(Bh+l)-1/(Bh+r)$. Sum the first $J$ terms, rounding down each term in units of $10^{-24}$. For the rest use
\[
 \sum_{J\le h<T}\frac{r-l}{(Bh+l)(Bh+r)}
 \ge \int_J^T\frac{r-l}{(Bz+r)^2}\,dz.
\]
All arguments to the Chebyshev functions are at least $N_0/(BT)\ge2^{150}>e^{100}$. Table 8 of Broadbent et al., row 100, and Rosser–Schoenfeld (3.36), as cited in `logdel/Proof.md`, give a two-sided relative error for $\theta$ below $\epsilon=2.46\cdot10^{-12}$. Indeed $2.45299\cdot10^{-12}+1.42620\cdot2^{-75}<\epsilon$. If there are $s$ chambers, the total error per unit $N$ costs at most
\[
 \epsilon\left[\sum_{[l,r)}(l^{-1}+r^{-1})+\frac{2s}{B}(1+\log T)\right].
\]
Here the first sum covers the initial block. Later blocks use $1/(Bh+l)\le1/(Bh)$. At most $sT$ boundary primes require a one-prime adjustment. Each of the ten exceptional linear factors identified in the normalization proof has absolute value at most $4N$. Their combined charge, including all boundary primes, is at most $(sT+10)\log(4N)$, whose ratio to $N$ decreases for $N\ge N_0$. The verifier also charges nine nats for the additive lcm endpoint terms. The deletion mass before these latter charges exceeds $0.056622771262$ per unit $N$.

Use the paired-Cauchy radius $R=24.485727$. The derivative test in `logdel/Proof.md` and the inequality $R^2<28\cdot70$ bound all three coefficient integrals. In that proof’s notation the rational interval verifier gives
\[
 G/h<4.052931483266,\qquad \lceil25+G(N_0+2B)+18G/h\rceil<2^{220}.
\]
These inequalities give the displayed estimate at every positive coefficient height.

The same certificate compares the model’s limiting scores for the thirteen odd parameters $15\le B\le39$. The smallest is at $B=27$, with score in $[4.0529314,4.0529315]$. The runner-up is $B=23$, with score in $[4.0529384,4.0529385]$. For these comparisons sum 1,024 periods with directed rounding. The lower tail above takes $T=\infty$, and an upper tail follows by integrating $(r-l)/(Bz+l)^2$ from $1023$ to infinity. The two physical maxima and the optimal coefficient radius solve the same cubic from the physical derivative. There is one root on each of $(0,25)$, $(25,49)$ and $(1225,10000)$. The exterior score tends to positive infinity at $1225^+$ and at infinity, so its only exterior stationary point is its minimum. The associated $R=\sqrt t-35$ satisfies $R^2<28\cdot70$ in every tested row. Rational Sturm isolation, dyadic bisection and log-series brackets give the score intervals in `logdel/limiting.out`.
