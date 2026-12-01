# Literal Bai blocks and the remaining prime divisors

Here the index is \(N=1,\ldots,8\); the powers \(A=1857N,\ B=3714N,\ C=5570N\) have **no rounding**. Write the three exact forms as \(I_j=a_j+b_j\pi\) with the \(i\int\) sign convention. The decimal sizes are inconvenient for printing. The scripts generate reduced fractions on demand, and the text transcripts identify the full numerators and denominators by SHA-256.

## Independent extraction of the coefficient at the pole

Set \(X=(t+5)/10,\ f=1-2X,\ g=2-14X+39X^2-50X^3+25X^4,\ h=1-X\). Then \(t^2=25f^2,\ Q(t^2)=400g\). Let \(S=f^{2A}g^B/h^{C+1}=\sum_{n\ge0}s_nX^n\). For \(D=fgh\) and \(U=2Af'gh+Bfg'h-(C+1)fgh'\) we have \(DS'=US,\ D(0)=2\). Equating coefficients gives the exact integer recurrence
\[
 2n s_n=\sum_{i=1}^{\min(6,n)}\bigl([X^{i-1}]U-(n-i)[X^i]D\bigr)s_{n-i},\qquad s_0=2^B .
\]
The integrand has both poles in the factors \((t+5)^{C+1}(5-t)^{C+1}\). Its coefficient of \((t+5)^{-1}\) is obtained by taking \([X^C]\) of the remaining Taylor series and dividing by \(10^{2C+1}\). The coefficient on \(\pi\) is minus half this residue. Thus
\[
 b_j=-\frac{25^{A+j}400^B}{4\cdot10^{2C}}\sum_{r=0}^{2j}(-2)^r\binom{2j}r\,s_{C-r}.
\]
This procedure requires no root finding and no numerical value of \(\pi\).

## Independent exact reconstruction and a test of the converse

Write \(D_*=\max(C,2(A+2B-C)+4)\), \(L=\operatorname{lcm}(1,\ldots,D_*)\), \(H=10B-5C\). Before applying **any** large-prime deletion, the endpoint proof makes \(K a_j,K b_j\) integers for \(K=25\cdot2^{4-\lfloor H/2\rfloor}L\). Use the weaker lattice with \(W=5^4\,2^{\lfloor C/2\rfloor}K\). For all eight indices the exact comparison \(8\cdot64W<2^{\lfloor1.69C\rfloor}\), together with the certified physical bound \(|I_j|<2\cdot5^j e^{-1.17454394C}\), gives \(|W I_j|<1/8\).

For an independent rational enclosure of \(\pi\) use Machin's identity \(\pi=16\arctan(1/5)-4\arctan(1/239)\). It follows by the tangent addition formula, with all angles in the first quadrant. Binary splitting sums the rational alternating arctangent series. Each first omitted term is less than \(2^{-356008}\) by the choice of the term count. Outward integer rounding on a \(2^{-356000}\) grid gives the recorded enclosure of \(\pi\). Now \(W a_j\) lies within \(1/8\) of \(-W b_j\pi\). Exact endpoints show there is precisely one integer in the resulting interval. This recovers the rational part without assuming any prime deletions. The resulting exact fractions also enclose **all 24 physical integrals** with relative width below \(2^{-60000}\); this separate interval test uses the same Machin enclosure.

For every prime \(p>\sqrt {D_*}\), \(p\le D_*\) and \(p>5\), \(K\) contains exactly one copy of \(p\). Dropping that copy preserves integrality of all three cleared rows if and only if the six reduced fractions \(a_j,b_j\) are all integral at \(p\). The verifier forms the least common multiple of their denominators, tests divisibility at **every** eligible prime, and compares the entire list with the independently computed three-moment support-gap test. They agree for each of these eight unrounded blocks. This is a finite converse for these exact blocks only. The separate examples for the rounded family in the rank section show why this observation cannot be generalized on finite evidence.

| Block | Prime tests | Joint deletions | Missed by support | Certified relative bits |
|---:|---:|---:|---:|---:|
| 1 | 919 | 150 | 0 | 319770 |
| 2 | 1710 | 290 | 0 | 283555 |
| 3 | 2463 | 409 | 0 | 247341 |
| 4 | 3184 | 525 | 0 | 211129 |
| 5 | 3893 | 644 | 0 | 174917 |
| 6 | 4587 | 755 | 0 | 138704 |
| 7 | 5271 | 866 | 0 | 102491 |
| 8 | 5957 | 987 | 0 | 66278 |

In total the comparison covers 27,984 prime–block pairs and recovers all 4,626 deletions. The last column is the weakest of the three relative-precision certificates in that block.

## Independent physical quadrature at the first two blocks

For the two literal index triples, write $y=t^2$, $D=25-y$ and
\[
  G(t)=2^{9400}\frac{[y(y^2+6y+25)^2]^{1857}}{D^{5570}}.
\]
The integrand of the scaled moment $2^{9400N}I_j$ is $5y^jG(t)^N/D$ before multiplication by $i$. Real coefficients and conjugate endpoints give the scaled moment as minus twice the imaginary part of its half-contour integral from $0$ to $w=-1+2i$. The scaling keeps the peak values within the working precision; it leaves the relative comparison unchanged.

The first half-contour is $0\to -0.354032364455+1.430058385615i\to w$. The second passes successively through $-0.1594+0.6436i$, $-0.3521+1.4293i$, and $-0.612+1.661i$ between the same endpoints. Both are homotopic inside the pole-free rectangle $[-1,0]+[0,2]i$. On each segment the program uses composite 96-point Gauss–Legendre quadrature, with 64 equally long panels and 155 decimal digits on the first contour, and 48 panels and 165 digits on the second. It evaluates the independent exact fractions $a_j+b_j\pi$ at 30,000 decimal digits. For each of the six scaled integrals, the three pairwise relative differences are less than $10^{-152}$. The largest observed ratio of the sum of absolute quadrature contributions to the absolute imaginary part of their sum is below 48. These are numerical cross-checks of the signed integrals; the rigorous contour and rational-enclosure certificates are proved separately. See `fullblocks/quadrature.py` and `fullblocks/quadrature.out`.

## Independent exact primitives by contiguity

This second calculation obtains both rational columns directly. It does not use an approximation to \(\pi\), a bound for the physical integral, a denominator bound, or an estimated prime saving.

Let \(s_j\) denote either column of the rank lemma for \((A,B,C)\), and write \(v=(s_0,s_1,s_2)^T\). Put \(L=(25-y)(y^2+6y+25)\) and \(Q=y^2+6y+25\). For \(j\ge0\), let
\[
 U_j=(2j+1+2A)L+2yL'+2By(25-y)Q'+2(C+1)yQ.
\]
As proved by differentiating the exact primitive in the rank lemma, \(\sum_{\ell=0}^3 [y^\ell]U_j\,s_{j+\ell}=0\). Its leading coefficient is odd and nonzero. Form the rational matrix \(S_j\) that shifts the moment triple starting at \(j\) one place: its first two rows select the second and third entries, and its third row has entries \(-[y^i]U_j/[y^3]U_j\), \(i=0,1,2\).

Increasing \(A\) by one transports \(v\) by \(S_0\). Increasing \(B\) by one multiplies the inserted polynomial by \(y^2+6y+25\), hence transports \(v\) by \(S_1S_0+6S_0+25I\). For increasing \(C\) by one, compute \(S_0\) at the **new** pole index, since multiplication by \(25-y\) takes the new rational differential back to the old. Apply \((25I-S_0)^{-1}\). The inverse always exists: the characteristic polynomial of this companion matrix is \(U_0(Y)/[y^3]U_0\). With the new index \(C'=C+1\), evaluation at 25 gives \(U_0(25)=50C'Q(25)\ne0\), using \(L'(25)=-Q(25)\). The constant term of the homogeneous logarithmic part and the rational part are transported separately by these rational matrices.

At \((A,B,C)=(0,0,0)\) direct polynomial division gives the three rational parts \(0,20,1480/3\) and the corresponding \(\pi\)-coefficients \(-1/4,-25/4,-625/4\). For example \(i\int 5/(25-t^2)\,dt=-\pi/4\) between the Gaussian endpoints, and ordinary antiderivatives evaluate the polynomial quotient in the other two cases. Starting with these six values we increment \((A,B,C)\) by \((1857,3714,5570)\) eight times. Exact integer matrices with a common denominator per matrix are multiplied by recursive binary splitting. Per-block hashes and the combined hash in contiguity_check.out coincide with the residue, weak-lattice, and Machin reconstruction for all 24 rational pairs. Consequently the denominators used for all 27,984 prime–block checks were independently verified by exact rational arithmetic.
