# A self-contained effective tail for the Chebyshev functions

Write \(\psi(x)=\sum_{p^j\le x}\ln p\) and \(\theta(x)=\sum_{p\le x}\ln p\).
For \(\ln x\ge2^{435}\) we prove
\[
 |\psi(x)/x-1|<2^{-41},\qquad |\theta(x)/x-1|<2^{-40}.
\]
Both errors are smaller than \(2.46\cdot10^{-12}\). Below, Rosser–Schoenfeld (3.36) is used only to convert the bound for \(\psi\) to one for \(\theta\).

**A finite zero-free rectangle.** Start with \(u=\ln x\ge2^{434}\), and set
\(T=u^{1/7}\ge2^{62}\), \(\eta=T^{-6}\), \(c=1+1/u\), \(a=1-\eta\). For \({\rm Re}\,s>0\), \(s\ne1\), elementary partial summation gives
\[
 \zeta(s)=\frac{s}{s-1}-s\int_1^\infty \{v\}v^{-s-1}\,dv .
\]
This constructs the continuation, since the integral and its derivatives converge locally uniformly in this half-plane. For \(a\le {\rm Re}\,s\le1+\eta\), \(1/8\le |{\rm Im}\,s|\le2T\), it gives \(|\zeta(s)|<8T\), \(|\zeta'(s)|<8T\). Indeed
\[
 |s|\le2T+2,\quad |\zeta|\le 1+8+|s|/a,\quad |\zeta'|\le64+1/a+|s|/a^2 .
\]
The last estimate uses \(\int_1^\infty v^{-a-1}\ln(v)\,dv=1/a^2\).

The absolutely convergent Euler product at \(\sigma=1+\eta\) and the identity \(3+4\cos t+\cos(2t)=2(1+\cos t)^2\ge0\) give
\[
 |\zeta(\sigma)|^3|\zeta(\sigma+it)|^4|\zeta(\sigma+2it)|\ge1 .
\]
To see this, expand the logarithm of the product on the left in its prime-power series. The combined coefficient for each prime power is nonnegative. Since \(0<\zeta(\sigma)\le1+1/\eta\le2/\eta\), for \(1/8\le|t|\le T\) the middle zeta value has absolute value at least \(T^{-19/4}/64^{1/4}\). Moving horizontally from \(\sigma\) to any real part in \([a,c]\) costs at most \(16T^{-5}\). Since \(16T^{-1/4}<1/(2\cdot64^{1/4})\), the resulting modulus is at least half the preceding lower bound and exceeds \(T^{-5}/2\). Thus \(|\zeta'/\zeta|<16T^6\) there.

For \(|t|\le1/8\), use
\[
 G(s)=(s-1)\zeta(s)=s-s(s-1)\int_1^\infty\{v\}v^{-s-1}\,dv .
\]
Here \(|s-1|\le1/7\), \(|s|\le8/7\), \(a\ge99/100\). Consequently \(|G-1|\le(1+|s|/a)/7<1/2\) and \(|G'|\le1+(1+2/7)/a+(8/49)/a^2<4\). Thus \(\zeta\) has no zeros there. On the left boundary \(|\zeta'/\zeta|\le8+1/\eta\). In the rectangle the only pole of \(-\zeta'/\zeta\) is at \(s=1\), with residue 1. On the left and both horizontal boundaries its absolute value is at most \(20T^6\).

**Smoothing.** Take \(b=2^{-50}\), \(d=128\), \(K(s)=((e^{bs}-1)/(bs))^d\). Let \(\Psi_*(x)\) be the average of \(\psi(x\exp(v_1+\cdots+v_d))\) for independent uniform \(v_i\in[0,b]\). Then
\[
 \Psi_*(x)=\frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty}
 (-\zeta'/\zeta)(s)\,x^s K(s)\,\frac{ds}{s}.
\]
Indeed the continuous function \(f(t)=\Pr(t+\sum v_i\ge0)\) vanishes for \(t<-db\), equals one for \(t\ge0\), and its bilateral Laplace transform is \(K(s)/s\) by direct integration. Fourier inversion on the line \({\rm Re}\,s=c\) applies since the transform is absolutely integrable. Evaluate \(f(\ln(x/n))\) and sum over \(n\) with weights \(\Lambda(n)\). Absolute convergence permits the interchange. The Dirichlet series for \(-\zeta'/\zeta\) follows by differentiating the Euler product on \({\rm Re}\,s>1\). On the original line it has modulus at most \(\sum(\ln n)n^{-c}\le4u^2\). For each \(n\ge2\) integrate over \([n-1,n]\), using \(n^{-c}\le y^{-c}\), \(\ln n\le\ln y+\ln2\). The resulting integral over \([1,\infty)\) is at most \(u^2+u\).

Shift the contour through height \(T\) onto \({\rm Re}\,s=a\), picking up \(xK(1)\). Throughout the strip \(|K(s)|\le e^{dbc}<2\), by the integral representation \((e^{bs}-1)/(bs)=\int_0^1 e^{bst}dt\). For \(|t|\ge T\) also \(|K(s)|\le(3/(b|t|))^d\). The two infinite tails on the original line together contribute at most \(12xT^{14}(3/(bT))^{128}\), since \(x^{c-1}=e<3\), \(u^2=T^{14}\), and \(\int_T^\infty t^{-129}dt=T^{-128}/128\). The two horizontal integrals contribute less than \(200xT^6(3/(bT))^{128}\), using length at most \(2\eta\) each. The left line contributes less than \(200x T^7 e^{-T}\), because \(x^{a-1}=e^{-u\eta}=e^{-T}\), \(|s|^{-1}<2\), and the length is \(2T\). Each relative error is \(<2^{-100}\). For the first two use \(3/b<2^{52}\), \(T\ge2^{62}\), and note the net powers of \(T\) are negative. For the last, \(T-7\ln T\) increases for \(T>7\), and the inequality at \(2^{62}\) follows from \(\ln2<1\). Thus \(|\Psi_*(x)/x-K(1)|<2^{-98}\).

**Unsmoothing.** If \(\ln x\ge2^{435}\), both \(x\) and \(xe^{-db}\) satisfy the preceding estimates. By monotonicity
\[
 \Psi_*(xe^{-db})\le\psi(x)\le\Psi_*(x),\qquad 1\le K(1)\le e^{db}.
\]
Since \(db=2^{-43}\), \(e^{db}<1+2db\) and \(e^{-db}>1-db\), the absolute relative error for \(\psi\) is below \(2db+2^{-98}<2^{-41}\). Rosser–Schoenfeld (1962), Theorem 13 (3.36), gives \(0\le\psi(x)-\theta(x)<1.42620\sqrt{x}\). Here \(1.42620/\sqrt{x}<2^{-42}\), proving the asserted estimate for \(\theta\).
