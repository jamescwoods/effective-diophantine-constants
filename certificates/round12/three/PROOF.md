# Two effective logarithmic forms for the primes 2 and 3

For integers $w,u,v$, put $H=\max(|u|,|v|)\ge1$. At all heights,
$$
 |w+u\ln2+v\ln3|>2^{-386700} H^{-4.110075},
 \qquad |w+u\ln2+v\ln3|>2^{-11950400}H^{-4.110038}.
$$
A smaller certificate gives $2^{-12122}H^{-4.110543}$. The latter also gives, with the accompanying continued-fraction certificates,
$$
 |q\ln3-p|\ge(\ln3-1)q^{-4.111265},
 \qquad |k\ln2-m\ln3|\ge\ln(4/3)m^{-4.110715}.
$$
Here $p,k$ are arbitrary integers and $q,m\ge1$. The constants multiplying the powers are optimal at $q=m=1$; equality occurs only for $p=1$, respectively $k=2$. In the usual $|\ln3-p/q|$ normalization the unrestricted inhomogeneous theorem also gives an effective irrationality exponent 5.110038 with its stated smaller prefactor.

## Exact arithmetic

Both certificates use $t=(x-35)^2, D=x(70-x)=1225-t$ and intervals $I_1=[35,40],I_2=[40,42]$. The only difference is the explicit list $(P_i,s_i)$ in profile_compact.py or profile_sharp.py. Those files, with polynomials in descending powers of $t$, form the coefficient tables of this proof. Put $v_i=s_i/10^{11}$ and $d_i=\deg P_i$. Exact sums give $\sum d_iv_i=3/2$. The first two polynomials are $t-49,t-25$. For $n\ge1$, round $nv_i$ upward to $a_i$ of the chosen parity. Use all even powers for equal-sign combinations and the first two odd for opposite signs. Thus $0\le a_i-nv_i<2$. Write $N=\prod_iP_i(t)^{a_i}$, $R_n=N/D^{n+1}$, and $\omega_j=\int_{I_j}R_n(x)\,dx$.

For $p=(2,3,5,7)$ respectively, use $r_p=(3,1,1,1)$, $T_p=v_p(70)=(1,0,1,1)$. Compute $v_{ip}=\min_j(v_p([x^j]P_i((x-35)^2))+jr_p)$, $V_p=\sum_i a_i v_{ip}$. Set
$$
 C_n=70\,\mathrm{lcm}(1,\ldots,n+4\sum d_i)
 \prod_p p^{\max(0,(r_p+T_p)n-V_p)}.
$$
By symmetry the paired poles have the same coefficient $A_j$ at $x^{-j},(70-x)^{-j}$. The Taylor formula $A_j=[x^{n+1-j}]N/(70-x)^{n+1}$ gives valuation at least $V_p-(n+1)T_p-r_p(n+1-j)$, since $r_p\ge T_p$ and all binomial coefficients are integral. Including the leading factor 70, the prime-power multiplier makes $A_j$ an integer divisible by every endpoint and its reflection to the power $j-1$. All other primes are already integral. The polynomial part has integer coefficients by monic division up to sign, and degree less than $n+4\sum d_i-2$. The lcm clears its primitive and all nonsimple-pole primitives. The simple-pole primitive is $A_1\ln(x/(70-x))$. Thus $C_n A_1$ and $C_n(\omega_j-A_1 L_j)$ are integers for $L_1=\ln(4/3), L_2=\ln(9/8)$.

## Archimedean audit

Let $G(t)=D^{-1}\prod |P_i(t)|^{v_i}$. A signed primitive Euclidean remainder sequence for $Q=\prod P_i$ checks that its last term is a nonzero constant and that all its roots lie in $[0,49]$, including both endpoints. At a nonroot the stationary polynomial, up to a nonzero factor, is $Q[1+D\sum v_iP_i'/P_i]$. The verifier counts its roots by an independent exact Sturm sequence and encloses each in its own rational bracket of radius $2\cdot10^{-10}$. It bisects 59 times before interval Horner evaluation. Zero maxima can be discarded because the positive interior profile exceeds zero. The derivative equation for the actual powers at general $n$ is the strictly decreasing secular expression
$$
 n+1-\sum a_i d_i+\sum_{r:Q(r)=0} a(r)(1225-r)/(t-r)=0.
$$
Here $a(r)>0$ is the exponent of its factor. Thus there is one nonzero extremum per root gap for every $n$; the actual Sturm test is repeated at $n=1,3,5$ in both orientations.

An upper bound $U\ge\log_2\max G$ and a common lower bound $u\le\log_2 G$ on one fixed interval in each integration range are recorded in the transcript. The two lower intervals have half-length $10^{-19}$. Upper rounding losses use $\prod_i\max(1,\sup|P_i|)^2$. Lower rounding losses use $\prod_i\min(1,\inf|P_i|)^2$ in the selected interval, $dt/dx\le14$ and $D\le1225$. With the losses $E,F$ below, $|\omega_j|<2^{E+nU}$ and $|\omega_j|>2^{-F+nu}$.
On the Cauchy circle of radius $R=25.211$, every numerator zero as a polynomial in $x$ lies in $[28,42]$. Pair $n$ zeros with $n$ factors $70-x$; there are at least $3n$ zeros available. The modulus of $(x-v)/(70-x)$ is largest at $-R$ because $R^2<70v$. The remaining zeros have the same maximizing point and the unused pole denominator is greater than 1. Cauchy's coefficient inequality for $A_1$ therefore gives $|A_1|\le 2^{E_b+nb}$, where $b=\sum v_i\log_2 P_i((35+R)^2)-\log_2(R(70+R))$. The rounding loss $E_b$ bounds $2\sum_i\log_2\max(1,P_i((35+R)^2))$.

|Profile|Factors|Sum of degrees|Interior extrema|$E,F,E_b$|upper bound on prime content $c$ in bits|upper bound on $b$|
|---|---:|---:|---:|---|---:|---:|
|Compact|16|37|36|707, 77, 1174|.467586815|6.545230267|
|Sharp|23|68|67|1322, 77, 2171|.467204187|6.545773371|

## Choosing the integral

Here $c=\sum_p\max(0,r_p+T_p-\sum_i v_i v_{ip})\log_2p$. If $\psi(x)\le(1+1/d)x+B$, set $c_1=c+(1+1/d)\log_2 e$ and $C_0=7+[B+4(1+1/d)\sum d_i]\log_2 e$. Then $\log_2 C_n<C_0+nc_1$. All comparisons in the code round outward. The all-positive-$x$ bound of Broadbent et al., Corollary 2.1 (arXiv:2002.11068v2, PDF p. 4), and Rosser–Schoenfeld, Theorem 13, (3.36), printed p. 71, give $\theta(x)\le(1+1.93378\cdot10^{-8})x$ and $\psi(x)-\theta(x)<1.42620\sqrt{x}$. Completing the square gives $B=1.42620^2/[4(1/d-1.93378\cdot10^{-8})]$. The tradeoff with $d=8000,B=827$ is the banked Round 11 finite sieve. No prime deletion is used.

Let $A=2u+3v,B'=u+2v$. They satisfy $H/5\le\max(|A|,|B'|)$, $|A|+|B'|\le8H$, and $u\ln2+v\ln3=A L_1+B'L_2$. If $AB'<0$, the parity choice gives $\omega_1>0>\omega_2$; otherwise use the all-even orientation. Put $h=-U-c_1>0, j=b+c_1, s=b-u_0$, with $u_0$ the common lower profile in the preceding section. Choose the least positive $n$ with $hn\ge\log_2 H+C_0+E+4$. Then
$$
 0<|C_n(A\omega_1+B'\omega_2)|<1/2.
$$
Subtracting $C_nA_1(w+u\ln2+v\ln3)$ gives an integer. If that integer is nonzero the absolute logarithmic form is greater than $1/(2C_n|A_1|)$. If it vanishes, sign alignment gives $|A_1|\,|w+u\ln2+v\ln3|\ge (H/5)2^{-F+nu_0}$. In particular $A_1\ne0$ at the chosen index. Using $n\le1+(\log_2 H+C_0+E+4)/h$, both bounds give an exponent at most $\max(j/h,s/h-1)$ and a valid power-of-two loss
$$
 \left\lceil\max\{1+C_0+E_b+j(C_0+E+4)/h+j,\quad
 3+F+E_b+s(C_0+E+4)/h+s\}\right\rceil .
$$
The transcript uses this formula with exact upper enclosures. The homogeneous two-log case on $25/16\le k/m\le2$ has coefficients $2k-3m\ge m/8$ and $k-2m\le0$ with absolute sum at most $m$. Here $u_0$ comes from the first interval alone and the additive $4$ in the choice of $n$ becomes $1$. Outside that strip the banked elementary bound $|k\ln2-m\ln3|>m/128$ handles every $m\ge3$ at the claimed exponent. The denominator $m=2$ is also covered by the finite bridge; $m=1$ is checked directly by nearest-integer comparison. The large-$m$ homogeneous tail uses the inherited $\psi(x)\le(1+1/6700)x-427$ at $x\ge16,000,000$. The code checks the first permissible $n$ exceeds this onset. At $J=2^{25}$ bits of $m$ the compact-profile tail has loss 2861 bits and exponent $<4.110629128$. Absorbing the loss costs at most $2861/J$. For $|q\ln3-p|$ apply the all-height form at $(u,v)=(0,q)$; $12122/2^{24}$ additional exponent absorbs its loss. The two finite continued-fraction bridges prove the respective prefactor inequalities below these cuts, and direct nearest-integer comparison gives equality at denominator one.

## Discovery and audit

The full form improves the printed exponent 4.116201 in Bondareva–Luchin–Salikhov, Chebyshevskii Sbornik 19 (2018), Theorem 1, DOI 10.22405/2226-8383-2018-19-1-15-25. We compare exact statements and make no claim to have exhausted unpublished literature. The weighted lattice-reduction search in the basis $1,(1225-t),\ldots,(1225-t)^d$ used coefficient divisibility to prescribe 2-, 3-, 5- and 7-adic contents, then optimized the auxiliary weights with successive linear-program constraints at newly located maxima. Polynomial factorization yielded 544 distinct irreducible options in the frozen large dictionary. discovery/refit.py and candidate_pool.txt reproduce the exploratory optimization; the rational witness alone enters the proof. The separate endpoint-only screen covered 471 eligible $(2,3)$-bases. Its best three-endpoint numerical objective was 4.12493 on the inherited symmetric triple. The asymmetric $[8,9,12]$ and $[24,27,32]$ gave 11.20 and 41.67. The two logs from $[64,72,81]$ coincide. These screenings use floating-point LPs as discovery tools.

Run `python verify_three.py` and `python verify_three.py --sharp` for the two full proofs; `--quick` skips the six auxiliary small-$n$ quadrature/primitive replays. The 600/1000-digit Decimal cross-check independently evaluates the primitive against a 120/180-node quadrature, with relative disagreement below $10^{-100}$ in every case. Exact normalized rational triples and their denominators are reconstructed; the transcript gives SHA-256 hashes as compact fingerprints.
