# A certified finite-grid floor for the reflected endpoint-only model

In the parameter box \(2\le B\le60,\ 0<a,b,c<B,\ B<a+b+c<2B,\ \gcd(a,b,c,B)=1\), the endpoint-only model with the stated clearing and full exact-differential prime-support savings has **ideal score strictly greater than 4.052** whenever its contraction is positive. This assertion covers all 1,936,769 profiles. Run aexact_grid.py with arguments 40520 60 10000. The recorded table lists the successive certified counts. No prime-sum estimate enters this assertion about the ideal score.

Write \(w=(a,b,c)/B\), \(T=\sum w_i>1\), \(D=\max(1,2(T-1))\), \(z=(0,25,49)\), \(v_i=1225-z_i\). Let \(U\) be the maximum physical logarithmic rate \(\sum w_i\ln|t-z_i|-\ln(1225-t)\) on \([0,49]\), \(V\) the infimum of the paired-Cauchy exterior expression \(\sum w_i\ln(y+v_i)-\ln y\) over admissible \(y=R(70+R)>0\). Let \(C=C_{\rm endpoint}+D-\int_{\{s\ge1/D:E(s)<0\}}s^{-2}ds\). The ideal score is \((V+C)/(-U-C)\). This is the particular normalization and majorant being delimited.

A lower bound on \(U\) uses its value at each of 21 integer points. For any \(y>0\), \(v\mapsto\ln(y+e^v)\) is convex, so
\[
 \sum_i w_i\ln(y+v_i)\ge T\ln(y+v_*),\qquad
 \ln v_*=T^{-1}\sum_i w_i\ln v_i .
\]
The unrestricted minimum over \(y>0\) of \(T\ln(y+v_*)-\ln y\) occurs at \(y=v_* /(T-1)\). Consequently
\[
 V\ge (T-1)\ln v_* +T\ln T-(T-1)\ln(T-1).
\]
Given an upper bound \(G\) for the prime credit integral, the code checks the directed lower bound for \(V+\nu U+(1+\nu)(C_{\rm endpoint}+D-G)>0\) at \(\nu=4.052\). That proves the result in the positive-contraction case. In the other case the model yields no finite exponent.

First \(G\le D\). When this bound does not suffice, the code integrates the exact admissible chambers up to one of the successive cutoffs \(K=4,8,32,128,512,2048,8192\), paying \(1/K\) for the entire remaining tail. In variable \(s\), the breakpoints are at integers and at the jumps of \(\lfloor as/B-1/2\rfloor,\lfloor bs/B\rfloor,\lfloor cs/B\rfloor\). The zero of the affine \(E\) in each cell and all these knots lie on the grid of denominator \(\operatorname{lcm}(2a,b,c,2(a+b+c-B))\). The code uses this grid exactly, including the initial \(1/D\), rounding each reciprocal width *up* in units of \(10^{-10}\). Every \(\ln k\) for \(1\le k\le1225\) is bounded by 16 terms of the positive atanh series and its geometric upper tail after extracting a power of 2, so only rational arithmetic enters the enclosures. The Jensen product of a nonnegative integer and a positive log lower bound uses downward integer division. Stage counts at \(\nu=4.052\) are \(1602329,326998,6074,1295,32,22,12,7\), with zero unresolved.

Integer safety follows from \(a,b,c,h=a+b+c-B\le59\). The chamber-grid denominator is at most \(4\cdot59^4<5\cdot10^7\); the endpoint coordinates in that grid through \(8192\) are below \(5\cdot10^{11}\). Each 64-bit intermediate in the floor and jump expressions is below \(10^{15}\) in magnitude. Each reciprocal-mass numerator is at most \(5\cdot10^7\cdot5\cdot10^{11}\cdot10^{10}<3\cdot10^{29}\), and the product of two endpoint coordinates is below \(3\cdot10^{23}\). Those calculations use signed 128-bit integers. Integer log products in the height calculation are below \(10^{15}\); the final signed comparison uses 128-bit integers. This finite result does not establish the optimal score among arbitrary degrees or clearings, nor among parameters beyond the box.

## Exact optimizer in the finite box

The stronger line in aexact_grid_fine.py identifies the unique minimizer. Run the preliminary C++ test at \(4.052932\); six profiles survive. For each, partition one exact period at every floor jump and affine zero. At each retained chamber \([l,r)\) in the base period, compute the first \(J=12000\) contributions
\[
 \frac{r-l}{(Bi+l)(Bi+r)}
\]
on an outward \(10^{-23}\) grid, clipping the initial interval at the lcm cutoff. The positive tail is bounded below by \((r-l)/(B(BJ+r))\) and above by \((r-l)/(B(B(J-1)+l))\). These follow by comparison with integrals of the two decreasing functions \((r-l)/(Bx+r)^2,\ (r-l)/(Bx+l)^2\). An exact integer Sturm chain locates the three stationary roots of the rate cubic, one in each physical gap and one between 1225 and 10000. There cannot be any further roots. The verifier bisects each 68 times and bounds their logarithmic rates by rational arithmetic. All three boundary limits on the exterior and the two physical gaps have the needed signs. In the exterior the rate goes to \(+\infty\) at the left pole and at infinity since \(T>1\). Each minimizing exterior root satisfies \(1225<t<79^2\), corresponding to the allowed radius \(\sqrt t-35<44\). Endpoint log constants and both facing sides of the prime credit give directed upper and lower score bounds.

Five survivors have score strictly greater than \(4.052932\). The score of \((13,14,14;27)\) belongs to \([4.052931482,4.052931483]\), which proves uniqueness and the overall floor \(>4.05293148\). This also separates the successful high-denominator additive perturbation from the complete finite grid.
