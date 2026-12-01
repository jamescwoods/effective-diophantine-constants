# Outward dilation at a saturated endpoint

**Theorem.** Let the degrees be positive integers $d_i$, the positive normalized rational weights be $v_i=w_i/B$, and $d=\sum_i d_i v_i>1$. Assume $d\le 2$, so the normalized unperturbed lcm cutoff is 1. Measure support gaps above $s=1$, with measure $ds/s^2$. For $0<\epsilon<1$, dilate all the weights to $(1+\epsilon)v_i$. If $c_i$ are integers with $0\le c_i\le d_i$ and $\sum c_i v_i=1$, the deleted support mass satisfies
\[
 L(\epsilon)=\frac{|E|}{B}\epsilon\ln(1/\epsilon)+O_{B,d}(\epsilon),\qquad
 E=\{0\le h<B:\ \sum d_i\{h v_i\}<1\}.
\]
It vanishes identically at zero. Every element of $E$ is a multiple of the lcm of the reduced denominators of the $v_i$ with $c_i>0$. The class $0\bmod B$ always belongs to $E$. Even without the saturation hypothesis there are positive-mass guaranteed chambers after outward dilation.

**Proof.** Write $u_i=(1+\epsilon)v_i$. The bound
\(\sum d_i\{u_i s\}\ge\sum c_i\{u_i s\}\ge\{(1+\epsilon)s\}\)
follows from nonnegative integer $c_i$. At $\epsilon=0$ the strict support test fails everywhere. For $\epsilon>0$, a gap requires $\lfloor(1+\epsilon)s\rfloor>\lfloor s\rfloor$. On $[k-1,k)$ this implies $s\ge k/(1+\epsilon)$. For $k\le T=\lfloor[4B(d+1)\epsilon]^{-1}\rfloor$, the lower endpoint exceeds $k-1$ and $h=(1+\epsilon)s-k\in[0,\epsilon k)$. Each fractional part is exactly $\{v_i k\}+v_i h$, because $v_i\le d$ and every fraction starts at least $1/B$ below 1. If $\sum d_i\{v_i k\}\ge1$, this excludes the full interval. Otherwise the starting sum is at most $1-1/B$, and adding at most $d\epsilon k$ leaves it strictly below $1-\epsilon k\le\{s\}$. (Open endpoints have measure zero.) Thus the integral over $[1,T)$ is exactly
\(\epsilon\sum_{2\le k\le T,\ k\bmod B\in E}k^{-1}\).
Its difference from $(|E|/B)\epsilon\ln T$ is $O_B(\epsilon)$, by splitting into $B$-blocks and comparing each reciprocal with the first and last reciprocals of its block. The entire tail is at most $1/T=O_{B,d}(\epsilon)$. Finally, $\sum_i c_i\{kv_i\}=k-\sum_i c_i\lfloor kv_i\rfloor$ is a nonnegative integer bounded above by $\sum_i d_i\{kv_i\}$. For $k\bmod B\in E$, that integer must vanish, so $kv_i\$ is integral for every $i$ with $c_i>0$.

Without exact saturation, take multiples $k=tB\ge2$ and $k\le 1/(4(d+1)\epsilon)$. On $[k/(1+\epsilon),k)$, every fractional part equals $v_i h$; the sum is strictly below $1/4$ and $\{s\}>3/4$. Each interval contributes $\epsilon/k$. This proves positive reciprocal mass of order at least $B^{-1}\epsilon\ln(1/\epsilon)$ for each fixed rational base. Costs in the limiting full-lcm profile move by at most a constant times $\epsilon$: the lcm rate is $\max(1,d-1)$, endpoint deficits are nonincreasing, the physical log-profile change is bounded above by $\epsilon\sum v_i\log^+\max_I|P_i|$, and the coefficient cost can retain the original negative Cauchy radius. Consequently the outward-dilated limiting prime-support score strictly improves the *undeleted* rate of any fixed rational profile with positive denominator margin, for sufficiently small $\epsilon$. This model statement supplies no explicit all-height exponent by itself.

For an overshoot $\delta=\sum c_i v_i-1>0$ at an undilated profile, the same floor test bounds the entire potential support mass above $s=1$ by
\[
 \delta(H_n-1)+\frac1n,\qquad n=\lceil1/\delta\rceil.
\]
Indeed on $[k,k+1)$ for $1\le k<n$ only $[(k+1)/(1+\delta),k+1)$ is possible, of mass $\delta/(k+1)$; the tail above $n$ has mass $1/n$. None of these geometric estimates use prime-sum constants.

The numerical tests in `bsearch_resonance.py` integrate the strict inequality with rational breakpoints, split each affine segment at its exact possible zero, and compare with the predicted truncated harmonic sum.
